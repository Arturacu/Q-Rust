//! Public-entry coverage for the bounded, fixed-label Parity Twine route.
//! Large checks cover admission, phase retention, topology and maps. The small
//! full-operator tests in phase_tree_parity_twine cover the core algebra.
use q_rust::backend::{Backend, BackendConfig};
use q_rust::ir::{Circuit, GateType, Operation};
use q_rust::parser::parse_qasm;
use q_rust::transpiler::{transpile, transpile_with_report, TranspilerConfig};
use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI};

fn gate(name: GateType, qubits: &[usize], params: &[f64]) -> Operation {
    Operation::Gate {
        name,
        qubits: qubits.to_vec(),
        params: params.to_vec(),
    }
}

fn backend() -> Backend {
    let config: BackendConfig =
        serde_json::from_str(include_str!("fixtures/heavy_hex_115.json")).unwrap();
    Backend::from_config(config)
}

fn config(backend: Backend, twine: bool) -> TranspilerConfig {
    let mut config = TranspilerConfig::builder()
        .backend(backend)
        .target_basis(["u", "cx"])
        .optimization_level(3)
        .phase_tree_routing(true)
        .phase_tree_native_qft(true)
        .phase_tree_parity_twine(twine)
        .post_routing_cleanup(false)
        .build();
    config.capture_phase_recovery = true;
    config
}

fn network(n: usize, encoded: bool) -> (Circuit, BTreeMap<u64, usize>) {
    let mut circuit = Circuit::new(n, n);
    let mut expected = BTreeMap::new();
    let mut pair = 0usize;
    // Multiplication by 7 permutes 115 labels. The small fallback uses 3.
    let order: Vec<_> = (0..n)
        .map(|q| if n == 115 { (7 * q + 3) % n } else { q })
        .collect();
    for (j, &wire) in order.iter().enumerate() {
        for &control in &order[..j] {
            pair += 1;
            // Every angle is nonzero and exactly representable. Include a
            // much smaller-than-optimization-tolerance phase deliberately.
            let half = if pair == 1 {
                2.0_f64.powi(-80)
            } else {
                (if pair.is_multiple_of(2) { 1.0 } else { -1.0 }) * pair as f64 * 2.0_f64.powi(-20)
            };
            *expected.entry(half.to_bits()).or_insert(0) += 2;
            *expected.entry((-half).to_bits()).or_insert(0) += 1;
            if encoded {
                circuit.add_op(gate(GateType::U, &[control], &[0.0, 0.0, half]));
                circuit.add_op(gate(GateType::CX, &[control, wire], &[]));
                circuit.add_op(gate(GateType::U, &[wire], &[0.0, 0.0, -half]));
                circuit.add_op(gate(GateType::CX, &[control, wire], &[]));
                circuit.add_op(gate(GateType::U, &[wire], &[0.0, 0.0, half]));
            } else {
                circuit.add_op(gate(GateType::CU1, &[control, wire], &[2.0 * half]));
            }
        }
        circuit.add_op(if encoded {
            gate(GateType::U, &[wire], &[FRAC_PI_2, 0.0, PI])
        } else {
            gate(GateType::H, &[wire], &[])
        });
    }
    *expected.entry(FRAC_PI_2.to_bits()).or_insert(0) += 2 * n;
    (circuit, expected)
}

fn permutation(map: &[usize], n: usize) {
    let mut sorted = map.to_vec();
    sorted.sort_unstable();
    assert_eq!(sorted, (0..n).collect::<Vec<_>>());
}

fn legal(circuit: &Circuit, backend: &Backend) {
    for op in &circuit.operations {
        match op {
            Operation::Gate {
                name: GateType::U,
                qubits,
                params,
            } => {
                assert_eq!(qubits.len(), 1);
                assert_eq!(params.len(), 3);
                assert!(params.iter().all(|v| v.is_finite()));
            }
            Operation::Gate {
                name: GateType::CX,
                qubits,
                params,
            } => {
                assert!(params.is_empty());
                assert!(backend.has_directed_edge(qubits[0], qubits[1]));
            }
            Operation::Measure { .. } | Operation::Barrier { .. } => (),
            other => panic!("unexpected native output {other:?}"),
        }
    }
}

#[test]
fn actual_115_topology_retains_every_signed_phase_and_maps_terminal_readout() {
    let target = backend();
    let spine: &[usize] = &include!("../src/transpiler/phase_tree_parity_twine_115.in");
    assert!(spine
        .windows(2)
        .all(|e| target.has_directed_edge(e[0], e[1]) && target.has_directed_edge(e[1], e[0])));
    assert!((0..115).all(|q| spine.contains(&q)
        || spine
            .iter()
            .any(|&s| target.has_directed_edge(q, s) && target.has_directed_edge(s, q))));
    let (source, expected) = network(115, true);
    let (output, plain) =
        transpile_with_report(&source, Some(config(target.clone(), true))).unwrap();
    assert_eq!(plain.phase_tree_parity_twine_pairs, Some(6555));
    assert!(plain.phase_tree_native_qft_selected);
    let raw = plain.qft_route_witness.as_ref().unwrap();
    permutation(&raw.initial_layout, 115);
    permutation(&raw.final_layout, 115);
    assert_eq!(plain.initial_layout.as_ref(), Some(&raw.initial_layout));
    assert_eq!(plain.final_layout.as_ref(), Some(&raw.final_layout));
    assert_ne!(raw.initial_layout, raw.final_layout);
    let raw_circuit = parse_qasm(&raw.routed_qasm).unwrap();
    let mut actual = BTreeMap::new();
    let mut balanced = 0;
    for op in &raw_circuit.operations {
        if let Operation::Gate {
            name: GateType::U,
            params,
            ..
        } = op
        {
            if params[0] == 0.0 && params[1] == 0.0 {
                *actual.entry(params[2].to_bits()).or_insert(0) += 1;
            } else {
                assert_eq!(params, &[FRAC_PI_2, -FRAC_PI_2, FRAC_PI_2]);
                balanced += 1;
            }
        }
    }
    assert_eq!(balanced, 115);
    assert_eq!(actual, expected);
    assert!(plain.numerical_budget.residual_sum >= 690.0 * f64::EPSILON);
    assert!(plain.numerical_budget.charged_error <= 1e-9);
    legal(&raw_circuit, &target);
    legal(&output, &target);
    let (ordinary, disabled) =
        transpile_with_report(&source, Some(config(target.clone(), false))).unwrap();
    assert!(disabled.phase_tree_native_qft_selected);
    assert_eq!(disabled.phase_tree_parity_twine_pairs, None);
    legal(&ordinary, &target);

    // Two terminal swaps form a non-self-inverse cycle. Its direction must be
    // reflected in both the public maps and every restored readout wire.
    let mut measured = source;
    measured.add_op(gate(GateType::SWAP, &[0, 1], &[]));
    measured.add_op(gate(GateType::SWAP, &[1, 2], &[]));
    for q in 0..115 {
        measured.add_op(Operation::Measure { qubit: q, cbit: q });
    }
    let cfg = config(target.clone(), true);
    let (with_readout, report) = transpile_with_report(&measured, Some(cfg.clone())).unwrap();
    assert_eq!(report.phase_tree_parity_twine_pairs, Some(6555));
    assert_eq!(report.initial_layout, plain.initial_layout);
    let base = plain.final_layout.unwrap();
    let mut expected_map = base.clone();
    expected_map.swap(0, 1);
    expected_map.swap(1, 2);
    assert_eq!(report.final_layout.as_ref(), Some(&expected_map));
    let readout: Vec<_> = with_readout
        .operations
        .iter()
        .filter_map(|op| match op {
            Operation::Measure { qubit, cbit } => Some((*qubit, *cbit)),
            _ => None,
        })
        .collect();
    assert_eq!(
        readout,
        (0..115).map(|q| (expected_map[q], q)).collect::<Vec<_>>()
    );
    assert_eq!(
        transpile(&measured, Some(cfg)).unwrap().operations,
        with_readout.operations
    );
    legal(&with_readout, &target);
}

#[test]
fn unsupported_topology_and_disabled_option_retain_native_qft_fallback() {
    let (source, _) = network(4, false);
    let mut target = Backend::new("four-site star", 4);
    target.set_coupling_map((1..4).flat_map(|site| [(0, site), (site, 0)]));
    let (enabled, report) =
        transpile_with_report(&source, Some(config(target.clone(), true))).unwrap();
    let (disabled, baseline) = transpile_with_report(&source, Some(config(target, false))).unwrap();
    assert!(report.phase_tree_native_qft_selected);
    assert_eq!(report.phase_tree_parity_twine_pairs, None);
    assert_eq!(enabled.operations, disabled.operations);
    assert_eq!(report.initial_layout, baseline.initial_layout);
    assert_eq!(report.final_layout, baseline.final_layout);
}

#[test]
fn public_entry_rejects_mid_circuit_measurement_before_specialized_admission() {
    let (mut source, _) = network(3, false);
    source
        .operations
        .insert(1, Operation::Measure { qubit: 0, cbit: 0 });
    for reported in [false, true] {
        let cfg = config(Backend::linear(3), true);
        let error = if reported {
            transpile_with_report(&source, Some(cfg)).unwrap_err()
        } else {
            transpile(&source, Some(cfg)).unwrap_err()
        };
        assert!(error.to_string().contains("mid-circuit measurement"));
    }
}
