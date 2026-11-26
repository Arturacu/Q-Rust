//! Pass infrastructure: the [`Pass`] trait and [`PassManager`].
//!
//! The pass manager is a sequential "run them all in order" loop. It supports
//! **conditional pass execution** via predicates over the [`PropertySet`], so
//! callers can consult analysis-pass output (e.g. [`crate::transpiler::profiler::CircuitProfilerPass`])
//! to skip expensive transformation passes when there is nothing to do.
//!
//! References:
//! - Hoult & Robinson 2018 (LLVM Devmtg), *The New Pass Manager* —
//!   establishes analysis-vs-transform separation and lazy invalidation.
//! - Sivarajah et al. 2020, *t|ket⟩: a retargetable compiler for NISQ
//!   devices*, Quantum Sci. Tech. 6 014003 — `CompilationUnit` /
//!   pass-prerequisite design.

use super::property_set::PropertySet;
use crate::ir::Circuit;

/// A transpiler pass: consumes a circuit, produces a (possibly) transformed one.
///
/// Passes share metadata via a [`PropertySet`] that lives on the [`PassManager`].
pub trait Pass {
    /// A short identifier used in diagnostics and debug output.
    fn name(&self) -> &str;

    /// Runs the pass, possibly reading or writing properties.
    fn run(&self, circuit: &Circuit, property_set: &mut PropertySet) -> Circuit;

    /// Fallible execution for compiler pipelines. Existing infallible passes
    /// inherit this adapter; passes that can fail must override it so failures
    /// cannot be mistaken for a successfully transformed circuit.
    fn try_run(
        &self,
        circuit: &Circuit,
        property_set: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        Ok(self.run(circuit, property_set))
    }

    /// Runs a pass on the previous pass's output. An in-place implementation
    /// must preserve the results, metadata and errors of borrowed execution.
    fn try_run_owned(
        &self,
        circuit: Circuit,
        property_set: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        self.try_run(&circuit, property_set)
    }

    /// Returns `true` if this pass only reads the circuit (does not
    /// transform it). Default: `false` (transformation pass).
    ///
    /// This flag is currently advisory: the pass manager does not use it
    /// for invalidation. Pure analysis passes (e.g. `CircuitProfilerPass`)
    /// should override to `true` so future versions of the manager can
    /// skip cloning the circuit.
    ///
    /// **Contract**: a pass overriding this to `true` asserts that it will
    /// return a circuit whose `operations`, `num_qubits`, and `num_cbits`
    /// are observationally equal to its input.
    fn is_analysis(&self) -> bool {
        false
    }
}

/// Internal storage for [`PassManager`] entries: either an unconditional
/// pass or one guarded by a predicate over the [`PropertySet`].
enum PassEntry {
    Always(Box<dyn Pass>),
    Conditional {
        pass: Box<dyn Pass>,
        predicate: Box<dyn Fn(&PropertySet) -> bool>,
    },
}

impl PassEntry {
    fn enabled(&self, properties: &PropertySet) -> Option<&dyn Pass> {
        match self {
            Self::Always(pass) => Some(pass.as_ref()),
            Self::Conditional { pass, predicate } if predicate(properties) => Some(pass.as_ref()),
            Self::Conditional { .. } => None,
        }
    }
}

/// Sequentially applies a list of [`Pass`]es, sharing a [`PropertySet`].
pub struct PassManager {
    entries: Vec<PassEntry>,
    /// Shared metadata — exposed so tests and downstream tools can inspect it.
    pub property_set: PropertySet,
}

impl std::fmt::Debug for PassManager {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PassManager")
            .field("num_passes", &self.entries.len())
            .finish()
    }
}

impl Default for PassManager {
    fn default() -> Self {
        Self::new()
    }
}

impl PassManager {
    /// Creates a new empty manager.
    pub fn new() -> Self {
        Self {
            entries: Vec::new(),
            property_set: PropertySet::new(),
        }
    }

    /// Appends a pass that runs unconditionally.
    pub fn add_pass(&mut self, pass: Box<dyn Pass>) {
        self.entries.push(PassEntry::Always(pass));
    }

    /// Appends a pass that runs only when `predicate(&property_set)` returns `true`.
    ///
    /// The predicate is evaluated at the moment the pass would run,
    /// against the current state of the property set — so passes earlier
    /// in the pipeline can populate analysis data the predicate consults.
    ///
    /// # Example
    /// ```no_run
    /// use q_rust::transpiler::optimization::InverseCancellationPass;
    /// use q_rust::transpiler::pass::PassManager;
    /// use q_rust::transpiler::profiler::{CircuitProfilerPass, ProfileReport};
    ///
    /// let mut pm = PassManager::new();
    /// pm.add_pass(Box::new(CircuitProfilerPass));
    /// pm.add_conditional(
    ///     Box::new(InverseCancellationPass),
    ///     |ps| {
    ///         ps.get::<ProfileReport>("profile_report")
    ///             .map(|r| !r.can_bypass_inverse_cancellation())
    ///             .unwrap_or(true)
    ///     },
    /// );
    /// ```
    pub fn add_conditional<F>(&mut self, pass: Box<dyn Pass>, predicate: F)
    where
        F: Fn(&PropertySet) -> bool + 'static,
    {
        self.entries.push(PassEntry::Conditional {
            pass,
            predicate: Box::new(predicate),
        });
    }

    /// Runs all passes in order, evaluating predicates lazily.
    pub fn run(&mut self, circuit: &Circuit) -> Circuit {
        let mut current = None;
        for entry in &self.entries {
            if let Some(pass) = entry.enabled(&self.property_set) {
                let input = current.as_ref().unwrap_or(circuit);
                current = Some(pass.run(input, &mut self.property_set));
            }
        }
        current.unwrap_or_else(|| circuit.clone())
    }

    fn apply(
        pass: &dyn Pass,
        input: &Circuit,
        current: Option<Circuit>,
        properties: &mut PropertySet,
    ) -> crate::error::Result<Circuit> {
        match current {
            Some(circuit) => pass.try_run_owned(circuit, properties),
            None => pass.try_run(input, properties),
        }
    }

    /// Runs passes in order and stops immediately on the first error.
    pub fn try_run(&mut self, circuit: &Circuit) -> crate::error::Result<Circuit> {
        let mut current = None;
        for entry in &self.entries {
            if let Some(pass) = entry.enabled(&self.property_set) {
                current = Some(Self::apply(pass, circuit, current, &mut self.property_set)?);
            }
        }
        Ok(current.unwrap_or_else(|| circuit.clone()))
    }

    /// Run the same pass sequence and collect diagnostics outside benchmark runs.
    /// Metric capture is deliberately opt-in because counting gates/depth takes time.
    pub fn try_run_profiled(
        &mut self,
        circuit: &Circuit,
    ) -> crate::error::Result<(Circuit, Vec<super::report::PassDiagnostic>)> {
        let mut current = None;
        let mut diagnostics = Vec::new();
        for entry in &self.entries {
            let Some(pass) = entry.enabled(&self.property_set) else {
                continue;
            };
            let started = std::time::Instant::now();
            let output = Self::apply(pass, circuit, current, &mut self.property_set)?;
            let elapsed_ns = started.elapsed().as_nanos() as u64;
            diagnostics.push(super::report::PassDiagnostic {
                elapsed_ns,
                layout_route_evaluations: self
                    .property_set
                    .get::<usize>("layout_route_evaluations")
                    .copied(),
                output: super::report::StageSnapshot::capture(pass.name(), &output),
            });
            current = Some(output);
        }
        Ok((current.unwrap_or_else(|| circuit.clone()), diagnostics))
    }

    /// Returns the number of registered entries (conditional + unconditional).
    ///
    /// # Example
    /// ```
    /// use q_rust::transpiler::pass::PassManager;
    /// let pm = PassManager::new();
    /// assert_eq!(pm.num_passes(), 0);
    /// ```
    pub fn num_passes(&self) -> usize {
        self.entries.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ir::{GateType, Operation};

    struct MockPass;
    impl Pass for MockPass {
        fn name(&self) -> &str {
            "MockPass"
        }
        fn run(&self, circuit: &Circuit, _props: &mut PropertySet) -> Circuit {
            let mut c = circuit.clone();
            c.add_op(Operation::Gate {
                name: GateType::ID,
                qubits: vec![0],
                params: vec![],
            });
            c
        }
    }

    /// Pass that records that it ran by setting a flag in the property set.
    struct FlagPass {
        key: &'static str,
    }
    impl Pass for FlagPass {
        fn name(&self) -> &str {
            "FlagPass"
        }
        fn run(&self, circuit: &Circuit, props: &mut PropertySet) -> Circuit {
            props.insert(self.key, true);
            circuit.clone()
        }
    }

    #[test]
    fn test_pass_manager() {
        let c = Circuit::new(1, 0);
        let mut pm = PassManager::new();
        pm.add_pass(Box::new(MockPass));
        let out = pm.run(&c);
        assert_eq!(out.operations.len(), 1);
    }

    #[test]
    fn test_conditional_pass_runs_when_predicate_true() {
        let c = Circuit::new(1, 0);
        let mut pm = PassManager::new();
        pm.add_conditional(Box::new(FlagPass { key: "ran" }), |_ps| true);
        pm.run(&c);
        assert_eq!(pm.property_set.get::<bool>("ran"), Some(&true));
    }

    #[test]
    fn test_conditional_pass_skipped_when_predicate_false() {
        let c = Circuit::new(1, 0);
        let mut pm = PassManager::new();
        pm.add_conditional(Box::new(FlagPass { key: "ran" }), |_ps| false);
        pm.run(&c);
        assert!(pm.property_set.get::<bool>("ran").is_none());
    }

    #[test]
    fn test_conditional_pass_can_read_earlier_property_state() {
        let c = Circuit::new(1, 0);
        let mut pm = PassManager::new();
        // First pass sets a flag.
        pm.add_pass(Box::new(FlagPass {
            key: "should_run_next",
        }));
        // Second pass runs only if that flag is set.
        pm.add_conditional(Box::new(FlagPass { key: "second_ran" }), |ps| {
            ps.get::<bool>("should_run_next").copied().unwrap_or(false)
        });
        pm.run(&c);
        assert_eq!(pm.property_set.get::<bool>("second_ran"), Some(&true));
    }

    #[test]
    fn fallible_paths_move_the_previous_output() {
        struct TrackInput(&'static str);

        impl Pass for TrackInput {
            fn name(&self) -> &str {
                self.0
            }

            fn run(&self, circuit: &Circuit, props: &mut PropertySet) -> Circuit {
                props.insert(self.0, false);
                circuit.clone()
            }

            fn try_run_owned(
                &self,
                circuit: Circuit,
                props: &mut PropertySet,
            ) -> crate::error::Result<Circuit> {
                props.insert(self.0, true);
                Ok(circuit)
            }
        }

        let circuit = Circuit::new(1, 0);
        for profiled in [false, true] {
            let mut manager = PassManager::new();
            manager.add_conditional(Box::new(TrackInput("skipped")), |_| false);
            manager.add_pass(Box::new(TrackInput("first")));
            manager.add_conditional(Box::new(TrackInput("second")), |properties| {
                properties.get::<bool>("first") == Some(&false)
            });
            let output = if profiled {
                let (output, diagnostics) = manager.try_run_profiled(&circuit).unwrap();
                assert_eq!(diagnostics.len(), 2);
                output
            } else {
                manager.try_run(&circuit).unwrap()
            };
            assert_eq!(output, circuit);
            assert_eq!(manager.property_set.get::<bool>("first"), Some(&false));
            assert_eq!(manager.property_set.get::<bool>("second"), Some(&true));
            assert_eq!(manager.property_set.get::<bool>("skipped"), None);
        }
    }

    #[test]
    fn owned_default_preserves_fallible_pass_errors() {
        struct Failure;

        impl Pass for Failure {
            fn name(&self) -> &str {
                "Failure"
            }
            fn run(&self, _: &Circuit, _: &mut PropertySet) -> Circuit {
                panic!("fallible pass must use try_run")
            }
            fn try_run(&self, _: &Circuit, _: &mut PropertySet) -> crate::error::Result<Circuit> {
                Err(crate::error::QRustError::InvalidConfig("fixture".into()))
            }
        }

        let mut manager = PassManager::new();
        manager.add_pass(Box::new(MockPass));
        manager.add_pass(Box::new(Failure));
        assert!(matches!(
            manager.try_run(&Circuit::new(1, 0)),
            Err(crate::error::QRustError::InvalidConfig(_))
        ));
    }

    #[test]
    fn test_pass_default_is_analysis_is_false() {
        assert!(!MockPass.is_analysis());
        assert!(!FlagPass { key: "x" }.is_analysis());
    }

    #[test]
    fn test_num_passes_counts_both_kinds() {
        let mut pm = PassManager::new();
        assert_eq!(pm.num_passes(), 0);
        pm.add_pass(Box::new(MockPass));
        assert_eq!(pm.num_passes(), 1);
        pm.add_conditional(Box::new(FlagPass { key: "x" }), |_| true);
        assert_eq!(pm.num_passes(), 2);
    }

    /// Verifies that `CircuitProfilerPass` (an analysis pass) does not mutate
    /// the circuit's observable state.
    #[test]
    fn test_circuit_profiler_pass_is_observationally_pure() {
        use crate::transpiler::profiler::CircuitProfilerPass;
        let mut c = Circuit::new(2, 0);
        c.add_op(Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        });
        c.add_op(Operation::Gate {
            name: GateType::CX,
            qubits: vec![0, 1],
            params: vec![],
        });
        // Contract assertion #1: the marker is set.
        assert!(CircuitProfilerPass.is_analysis());
        // Contract assertion #2: the run is observationally pure.
        let mut ps = PropertySet::new();
        let pre = c.clone();
        let post = CircuitProfilerPass.run(&c, &mut ps);
        assert_eq!(pre.operations, post.operations);
        assert_eq!(pre.num_qubits, post.num_qubits);
        assert_eq!(pre.num_cbits, post.num_cbits);
        // And the report was deposited.
        assert!(ps
            .get::<crate::transpiler::profiler::ProfileReport>("profile_report")
            .is_some());
    }
}
