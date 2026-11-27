//! Persistent JSON-lines adapter for matched, warmed compilation measurements.
//! The timed region calls the public pipeline and builds its configuration.
//! Parsing, serialization, transport, and independent verification are separate.
use q_rust::backend::Backend;
use q_rust::parser::parse_qasm;
use q_rust::transpiler::{
    transpile_with_report, RoutingBlockLookahead, RoutingSearchConfig, TranspilerConfig,
};
use serde_json::{json, Value};
use std::io::{self, BufRead, Write};
use std::num::NonZeroUsize;
use std::time::Instant;

fn compile_one(request: &Value) -> Result<Value, String> {
    let source = request["qasm"].as_str().ok_or("missing qasm")?;
    let topology = request["topology"].as_str().ok_or("missing topology")?;
    let width = request["physical_width"]
        .as_u64()
        .ok_or("missing physical width")? as usize;
    let logical = request["n_logical"]
        .as_u64()
        .ok_or("missing logical width")? as usize;
    let edges: Vec<(usize, usize)> = request["edges"]
        .as_array()
        .ok_or("missing edges")?
        .iter()
        .map(|edge| {
            let a = edge[0].as_u64().ok_or("invalid edge")? as usize;
            let b = edge[1].as_u64().ok_or("invalid edge")? as usize;
            if a >= width || b >= width || a == b {
                return Err("invalid edge");
            }
            Ok((a, b))
        })
        .collect::<Result<_, _>>()?;
    let parse_started = Instant::now();
    let circuit = parse_qasm(source).map_err(|e| e.to_string())?;
    let parse_ns = parse_started.elapsed().as_nanos() as u64;
    if circuit.num_qubits != logical || width < logical {
        return Err("width mismatch".into());
    }

    for field in ["layout_trials", "layout_iterations", "lookahead_size"] {
        if request.get(field).is_some() && request[field].as_u64().is_none() {
            return Err(format!("{field} must be an unsigned integer"));
        }
    }
    let block_scope = match request.get("routing_block_lookahead") {
        None => None,
        Some(value) => Some(match value.as_str() {
            Some("beam") => RoutingBlockLookahead::Beam,
            Some("both") => RoutingBlockLookahead::Both,
            _ => return Err("routing_block_lookahead must be beam or both".into()),
        }),
    };
    let routing_forward_sweep_limit = request
        .get("routing_forward_sweep_limit")
        .map(|value| {
            value
                .as_u64()
                .and_then(|value| usize::try_from(value).ok())
                .and_then(NonZeroUsize::new)
                .ok_or("routing_forward_sweep_limit must be a positive integer")
        })
        .transpose()?;
    for field in [
        "rank_progress",
        "layered_matching_line",
        "partial_matching_sparse",
        "partial_matching_next2",
        "partial_matching_adjoint",
        "partial_matching_adjoint_refinement",
        "partial_matching_swap_cost",
        "partial_matching_carried_beam",
        "partial_matching_native_depth_transfer",
        "capture_partial_matching_sparse",
        "capture_layered_matching_line",
        "phase_tree_routing",
        "phase_tree_native_qft",
        "structured_walk",
        "structured_grover",
        "phase_tree_parity_twine",
        "phase_tree_skip_numeric_blocks",
        "phase_tree_difference",
        "phase_tree_difference_depth",
        "phase_tree_line_schedule",
        "elide_output_permutations",
        "orient_swaps",
        "profile_passes",
        "two_qubit_block_synthesis",
        "recover_phase_gadgets",
        "commute_diagonal",
        "post_block_fusion",
        "prioritize_late_fusion",
        "encoded_swap_recognition",
        "clifford_simplification",
    ] {
        if request.get(field).is_some() && request[field].as_bool().is_none() {
            return Err(format!("{field} must be a boolean"));
        }
    }
    if request["phase_tree_line_schedule"].as_bool() == Some(true)
        && request["phase_tree_routing"].as_bool() != Some(true)
    {
        return Err("phase_tree_line_schedule requires phase_tree_routing".into());
    }
    if request["phase_tree_difference_depth"].as_bool() == Some(true)
        && request["phase_tree_difference"].as_bool() != Some(true)
    {
        return Err("phase_tree_difference_depth requires phase_tree_difference".into());
    }
    if request["phase_tree_difference"].as_bool() == Some(true)
        && request["phase_tree_routing"].as_bool() != Some(true)
    {
        return Err("phase_tree_difference requires phase_tree_routing".into());
    }
    let mut search = RoutingSearchConfig::default();
    if let Some(value) = request["layout_trials"].as_u64() {
        search.layout_trials = Some(value as usize);
    }
    if let Some(value) = request["layout_iterations"].as_u64() {
        search.layout_iterations = Some(value as usize);
    }
    if let Some(value) = request["lookahead_size"].as_u64() {
        search.lookahead_size = value as usize;
    }
    if let Some(value) = request["rank_progress"].as_bool() {
        search.rank_progress = value;
    }
    if let Some(value) = request["elide_output_permutations"].as_bool() {
        search.elide_output_permutations = value;
    }
    if let Some(value) = request["orient_swaps"].as_bool() {
        search.orient_swaps = value;
    }
    if let Some(value) = request["commute_diagonal"].as_bool() {
        search.commute_diagonal = value;
    }
    let mut effective_search = json!({
        "layout_trials":search.layout_trials.unwrap_or(10),
        "layout_iterations":search.layout_iterations.unwrap_or(3),
        "lookahead_size":search.lookahead_size, "rank_progress":search.rank_progress,
        "elide_output_permutations":search.elide_output_permutations, "orient_swaps":search.orient_swaps,
        "commute_diagonal":search.commute_diagonal,
        "tie_breaking":"deterministic lexicographic", "layout_start_seeds":"0..layout_trials"
    });
    let block_synthesis_enabled = request["two_qubit_block_synthesis"]
        .as_bool()
        .unwrap_or(true);
    let phase_recovery_enabled = request["recover_phase_gadgets"].as_bool().unwrap_or(true);
    let post_block_fusion_enabled = request["post_block_fusion"].as_bool().unwrap_or(true);
    let encoded_swaps_enabled = request["encoded_swap_recognition"]
        .as_bool()
        .unwrap_or(true);
    let clifford_enabled = request["clifford_simplification"].as_bool().unwrap_or(true);
    let started = Instant::now();
    let mut backend = Backend::new(topology, width);
    backend.set_coupling_map(edges.iter().flat_map(|&(a, b)| [(a, b), (b, a)]));
    let mut builder = TranspilerConfig::builder()
        .routing_search(search)
        .optimization_level(3)
        .layered_matching_line(request["layered_matching_line"].as_bool().unwrap_or(false))
        .partial_matching_sparse(
            request["partial_matching_sparse"]
                .as_bool()
                .unwrap_or(false),
        )
        .partial_matching_next2(request["partial_matching_next2"].as_bool().unwrap_or(false))
        .partial_matching_adjoint(
            request["partial_matching_adjoint"]
                .as_bool()
                .unwrap_or(false),
        )
        .partial_matching_adjoint_refinement(
            request["partial_matching_adjoint_refinement"]
                .as_bool()
                .unwrap_or(false),
        )
        .partial_matching_swap_cost(
            request["partial_matching_swap_cost"]
                .as_bool()
                .unwrap_or(false),
        )
        .partial_matching_carried_beam(
            request["partial_matching_carried_beam"]
                .as_bool()
                .unwrap_or(false),
        )
        .partial_matching_native_depth_transfer(
            request["partial_matching_native_depth_transfer"]
                .as_bool()
                .unwrap_or(false),
        )
        .phase_tree_routing(request["phase_tree_routing"].as_bool().unwrap_or(false))
        .phase_tree_native_qft(request["phase_tree_native_qft"].as_bool().unwrap_or(false))
        .structured_walk(request["structured_walk"].as_bool().unwrap_or(false))
        .structured_grover(request["structured_grover"].as_bool().unwrap_or(false))
        .phase_tree_parity_twine(
            request["phase_tree_parity_twine"]
                .as_bool()
                .unwrap_or(false),
        )
        .phase_tree_line_schedule(
            request["phase_tree_line_schedule"]
                .as_bool()
                .unwrap_or(false),
        )
        .phase_tree_difference_depth(
            request["phase_tree_difference_depth"]
                .as_bool()
                .unwrap_or(false),
        )
        .phase_tree_difference(request["phase_tree_difference"].as_bool().unwrap_or(false))
        .phase_tree_skip_numeric_blocks(
            request["phase_tree_skip_numeric_blocks"]
                .as_bool()
                .unwrap_or(false),
        )
        .profile_passes(request["profile_passes"].as_bool().unwrap_or(false))
        .two_qubit_block_synthesis(block_synthesis_enabled)
        .recover_phase_gadgets(phase_recovery_enabled)
        .post_block_fusion(post_block_fusion_enabled)
        .prioritize_late_fusion(request["prioritize_late_fusion"].as_bool().unwrap_or(false))
        .encoded_swap_recognition(encoded_swaps_enabled)
        .clifford_simplification(clifford_enabled)
        .backend(backend)
        .target_basis(["u", "cx"]);
    if let Some(limit) = routing_forward_sweep_limit {
        builder = builder.routing_forward_sweep_limit(limit);
    }
    if let Some(scope) = block_scope {
        builder = builder.routing_block_lookahead(scope);
        effective_search["routing_block_lookahead"] = request["routing_block_lookahead"].clone();
    }
    let mut config = builder.build();
    for (name, switch) in [
        (
            "recognize_x",
            &mut config.parity_recovery_policy.recognize_x,
        ),
        (
            "fold_z_shells",
            &mut config.parity_recovery_policy.fold_z_shells,
        ),
        (
            "fold_x_shells",
            &mut config.parity_recovery_policy.fold_x_shells,
        ),
        ("capture_phase_recovery", &mut config.capture_phase_recovery),
        (
            "capture_partial_matching_sparse",
            &mut config.capture_partial_matching_sparse,
        ),
        (
            "capture_layered_matching_line",
            &mut config.capture_layered_matching_line,
        ),
    ] {
        if let Some(value) = request.get(name) {
            *switch = value
                .as_bool()
                .ok_or_else(|| format!("{name} must be a boolean"))?;
        }
    }
    let (output, report) =
        transpile_with_report(&circuit, Some(config)).map_err(|e| e.to_string())?;
    let compile_ns = started.elapsed().as_nanos() as u64;
    if let Some(limit) = routing_forward_sweep_limit {
        effective_search["routing_forward_sweep_limit"] = json!(limit.get());
    }
    let pass_diagnostics: Vec<Value> = report.pass_diagnostics.iter().map(|p| json!({
        "pass":p.output.stage, "elapsed_ns":p.elapsed_ns, "layout_route_evaluations":p.layout_route_evaluations, "operations":p.output.num_ops,
        "two_qubit_gates":p.output.num_2q_gates, "swaps":p.output.num_swaps, "depth":p.output.depth
    })).collect();
    let block_stats = report.two_qubit_block_stats.as_ref().map(|s| {
        json!({
            "blocks_considered":s.blocks_considered, "synthesis_attempted":s.synthesis_attempted,
            "pure_cx_fast_paths":s.pure_cx_fast_paths, "accepted":s.accepted,
            "two_cx_certified_irreducible":s.two_cx_certified_irreducible,
            "cx_removed":s.cx_removed, "rejected_numerical":s.rejected_numerical,
            "rejected_no_cx_improvement":s.rejected_no_cx_improvement,
            "rejected_non_clifford_representation":s.rejected_non_clifford_representation,
            "residual_sum":s.residual_sum, "max_residual":s.max_residual
        })
    });
    let fusion_stats = report.post_block_fusion_stats.as_ref().map(|s| {
        let mut stats = json!({
            "runs_attempted":s.runs_attempted, "accepted":s.accepted,
            "u_gates_removed":s.u_gates_removed, "rejected_numerical":s.rejected_numerical,
            "exact_phase_gates_removed":s.exact_phase_gates_removed,
            "rejected_budget":s.rejected_budget, "residual_sum":s.residual_sum,
            "max_residual":s.max_residual
        });
        if request.get("prioritize_late_fusion").is_some() {
            stats["budget_prioritized"] = json!(s.budget_prioritized);
            stats["exact_rotation_gates_removed"] = json!(s.exact_rotation_gates_removed);
        }
        stats
    });
    let encoded_swap_stats = report.encoded_swap_stats.as_ref().map(|s| {
        json!({
            "candidates":s.candidates, "swaps_recognized":s.swaps_recognized,
            "operations_removed":s.operations_removed
        })
    });
    let clifford_stats = report.clifford_simplification_stats.as_ref().map(|s| {
        json!({
            "candidates":s.candidates, "rewrites":s.rewrites, "cx_removed":s.cx_removed,
            "depth_rejections":s.depth_rejections, "candidate_evaluations":s.candidate_evaluations,
            "insertion_cuts":s.insertion_cuts, "interior_rewrites":s.interior_rewrites,
            "budget_exhausted":s.budget_exhausted
        })
    });
    let clifford_retention_stats = report.clifford_retention_stats.as_ref().map(|s| {
        json!({
            "rewritten_output_cost":s.rewritten_output_cost,
            "retained_output_cost":s.retained_output_cost,
            "selected_output_cost":s.selected_output_cost,
            "selected_retained_input":s.selected_retained_input,
            "retained_compilation_failed":s.retained_compilation_failed,
            "attempted_rewrites":s.attempted_simplification.rewrites,
            "attempted_cx_removed":s.attempted_simplification.cx_removed
        })
    });
    let initial = report
        .initial_layout
        .unwrap_or_else(|| (0..logical).collect());
    let final_layout = report
        .final_layout
        .unwrap_or_else(|| (0..logical).collect());
    let mut result = json!({
        "status":"compiled", "compile_ns":compile_ns, "parse_ns":parse_ns,
        "out_qasm":output.to_qasm(None), "output_qubits":output.num_qubits,
        "initial_layout":initial[..logical].to_vec(), "final_layout":final_layout[..logical].to_vec(),
        "seed_used":false, "pass_diagnostics":pass_diagnostics, "effective_search":effective_search,
        "encoded_swap_recognition":encoded_swaps_enabled, "encoded_swap_stats":encoded_swap_stats,
        "clifford_simplification":clifford_enabled, "clifford_simplification_stats":clifford_stats,
        "clifford_retention_stats":clifford_retention_stats,
        "two_qubit_block_synthesis":block_synthesis_enabled, "two_qubit_block_stats":block_stats,
        "recover_phase_gadgets":phase_recovery_enabled, "post_block_fusion":post_block_fusion_enabled,
        "phase_gadgets_recovered_z_core":report.phase_gadgets_recovered_z_core,
        "phase_gadgets_recovered_x_core":report.phase_gadgets_recovered_x_core,
        "phase_gadgets_recovered":report.phase_gadgets_recovered, "post_block_fusion_stats":fusion_stats,
        "numerical_budget": {
            "accepted":report.numerical_budget.accepted, "rejected":report.numerical_budget.rejected,
            "residual_sum":report.numerical_budget.residual_sum,
            "charged_error":report.numerical_budget.charged_error,
            "allowance":q_rust::transpiler::numerical_policy::CIRCUIT_ERROR_ALLOWANCE
        },
        "pipeline":"Q-Rust public transpile_with_report O3; U/CX; optional exact phase recovery, encoded-SWAP recognition, cross-block Clifford simplification with final-output retention and diagonal routing dependencies; deterministic candidate ties and seeded layout starts; optional post-routing two-qubit block synthesis and checked local fusion"
    });
    if let Some(enabled) = request["prioritize_late_fusion"].as_bool() {
        result["effective_prioritize_late_fusion"] = json!(enabled);
        result["late_fusion_priority_applied"] = json!(report
            .post_block_fusion_stats
            .as_ref()
            .is_some_and(|s| s.budget_prioritized));
    }
    if let Some(enabled) = request["partial_matching_sparse"].as_bool() {
        let counts = report.partial_matching_sparse;
        result["effective_partial_matching_sparse"] = json!(enabled);
        result["partial_matching_sparse_selected"] = json!(counts.is_some());
        result["partial_matching_sparse_layers"] = json!(counts.map_or(0, |(layers, _)| layers));
        result["partial_matching_sparse_swaps"] = json!(counts.map_or(0, |(_, swaps)| swaps));
    }
    if let Some(enabled) = request["partial_matching_next2"].as_bool() {
        result["effective_partial_matching_next2"] = json!(enabled);
        result["partial_matching_next2_selected"] =
            json!(enabled && report.partial_matching_sparse.is_some());
    }
    if let Some(enabled) = request["partial_matching_native_depth_transfer"].as_bool() {
        let t = report
            .native_depth_transfer
            .as_ref()
            .cloned()
            .unwrap_or_default();
        result["effective_partial_matching_native_depth_transfer"] = json!(enabled);
        result["native_depth_transfer"] = json!({
            "attempted":t.attempted, "screened":t.screened, "eligible":t.eligible, "rank":t.rank,
            "history":t.history, "raw_reference":t.raw_reference, "raw_challenger":t.raw_challenger,
            "replayed":t.replayed, "timed_out":t.timed_out, "lowered":t.lowered, "selected":t.selected,
            "native_reference":t.native_reference, "native_challenger":t.native_challenger
        });
    }
    if let Some(enabled) = request["partial_matching_carried_beam"].as_bool() {
        let beam = report
            .partial_matching_carried_beam
            .as_ref()
            .cloned()
            .unwrap_or_default();
        result["effective_partial_matching_carried_beam"] = json!(enabled);
        result["partial_matching_carried_beam_attempted"] = json!(beam.attempted);
        result["partial_matching_carried_beam_completed"] = json!(beam.completed);
        result["partial_matching_carried_beam_timed_out"] = json!(beam.timed_out);
        result["partial_matching_carried_beam_lowered"] = json!(beam.lowered);
        result["partial_matching_carried_beam_selected"] = json!(beam.selected);
        result["partial_matching_carried_beam_transitions"] = json!(beam.transitions);
        result["partial_matching_carried_beam_finalists"] = json!(beam.finalists);
        result["partial_matching_carried_beam_raw_rank"] = json!(beam.raw_rank);
        result["partial_matching_carried_beam_history"] = json!(beam.history);
    }
    if let Some(enabled) = request["partial_matching_swap_cost"].as_bool() {
        let stats = report.partial_matching_swap_cost.unwrap_or_default();
        result["effective_partial_matching_swap_cost"] = json!(enabled);
        result["partial_matching_swap_cost_attempted"] = json!(stats.attempted);
        result["partial_matching_swap_cost_completed"] = json!(stats.completed);
        result["partial_matching_swap_cost_raw_policy"] = json!(stats.raw_policy);
        result["partial_matching_swap_cost_lowered"] = json!(stats.lowered);
        result["partial_matching_swap_cost_selected_policy"] = json!(stats.selected_policy);
    }
    if let Some(enabled) = request["partial_matching_adjoint_refinement"].as_bool() {
        let stats = report
            .partial_matching_adjoint_refinement
            .unwrap_or_default();
        result["effective_partial_matching_adjoint_refinement"] = json!(enabled);
        result["partial_matching_adjoint_refinement_selected"] = json!(stats.selected_round > 0);
        result["partial_matching_adjoint_refinement_reverse_attempts"] =
            json!(stats.reverse_attempts);
        result["partial_matching_adjoint_refinement_completed_rounds"] =
            json!(stats.completed_rounds);
        result["partial_matching_adjoint_refinement_selected_round"] = json!(stats.selected_round);
    }
    if let Some(enabled) = request["partial_matching_adjoint"].as_bool() {
        result["effective_partial_matching_adjoint"] = json!(enabled);
        result["partial_matching_adjoint_selected"] =
            json!(report.partial_matching_adjoint_selected);
    }
    if request["capture_partial_matching_sparse"].as_bool() == Some(true) {
        result["partial_matching_sparse_witness"] = json!(report
            .partial_matching_sparse_witness
            .as_ref()
            .map(|w| json!({
                "initial_layout": w.initial_layout,
                "final_layout": w.final_layout,
                "routed_qasm": w.routed_qasm,
            })));
    }
    if let Some(enabled) = request["layered_matching_line"].as_bool() {
        let counts = report.layered_matching_line;
        result["effective_layered_matching_line"] = json!(enabled);
        result["layered_matching_line_selected"] = json!(counts.is_some());
        result["layered_matching_line_layers"] = json!(counts.map_or(0, |(layers, _)| layers));
        result["layered_matching_line_swaps"] = json!(counts.map_or(0, |(_, swaps)| swaps));
    }
    if request["capture_layered_matching_line"].as_bool() == Some(true) {
        result["layered_matching_line_witness"] = json!(report
            .layered_matching_line_witness
            .as_ref()
            .map(|w| json!({
                "physical_path": w.physical_path,
                "layer_tokens": w.layer_tokens,
                "initial_layout": w.initial_layout,
                "final_layout": w.final_layout,
                "routed_qasm": w.routed_qasm,
            })));
    }
    if let Some(enabled) = request["phase_tree_routing"].as_bool() {
        result["effective_phase_tree_routing"] = json!(enabled);
    }
    if let Some(enabled) = request["phase_tree_native_qft"].as_bool() {
        result["effective_phase_tree_native_qft"] = json!(enabled);
        result["phase_tree_native_qft_selected"] = json!(report.phase_tree_native_qft_selected);
    }
    if let Some(enabled) = request["structured_walk"].as_bool() {
        result["effective_structured_walk"] = json!(enabled);
        result["structured_walk_steps"] = json!(report.structured_walk_steps);
    }
    if let Some(enabled) = request["structured_grover"].as_bool() {
        result["effective_structured_grover"] = json!(enabled);
        result["structured_grover_iterations"] = json!(report.structured_grover_iterations);
    }
    if let Some(enabled) = request["phase_tree_parity_twine"].as_bool() {
        result["effective_phase_tree_parity_twine"] = json!(enabled);
        result["phase_tree_parity_twine_selected"] =
            json!(report.phase_tree_parity_twine_pairs.is_some());
        result["phase_tree_parity_twine_pairs"] = json!(report.phase_tree_parity_twine_pairs);
    }
    if let Some(enabled) = request["phase_tree_line_schedule"].as_bool() {
        result["effective_phase_tree_line_schedule"] = json!(enabled);
        result["phase_tree_line_selected"] = json!(report.phase_tree_line_cx.is_some());
        result["phase_tree_line_cx"] = json!(report.phase_tree_line_cx.unwrap_or(0));
    }
    if let Some(enabled) = request["phase_tree_difference_depth"].as_bool() {
        let choice = report.phase_tree_difference_depth_choice;
        result["effective_phase_tree_difference_depth"] = json!(enabled);
        result["phase_tree_difference_depth_selected"] = json!(choice.is_some_and(|x| x.changed));
        result["phase_tree_difference_root"] = json!(choice.map(|x| x.root));
        result["phase_tree_difference_two_qubit_depth"] = json!(choice.map(|x| x.two_qubit_depth));
    }
    if let Some(enabled) = request["phase_tree_difference"].as_bool() {
        result["effective_phase_tree_difference"] = json!(enabled);
        result["phase_tree_difference_selected"] = json!(report.phase_tree_difference_cx.is_some());
        result["phase_tree_difference_cx"] = json!(report.phase_tree_difference_cx.unwrap_or(0));
    }
    if let Some(enabled) = request["phase_tree_skip_numeric_blocks"].as_bool() {
        result["effective_phase_tree_skip_numeric_blocks"] = json!(enabled);
        result["phase_tree_selected"] = json!(report.phase_tree_selected);
        result["phase_tree_numeric_blocks_skipped"] = json!(report
            .two_qubit_block_stats
            .as_ref()
            .map(|s| s.skipped_tree_numeric_blocks));
    }
    if let Some(captured) = report.phase_recovery_output_qasm {
        result["phase_recovery_output_qasm"] = json!(captured);
    }
    if let Some(witness) = report.qft_route_witness {
        result["qft_route_witness"] = json!({
            "raw_qasm": witness.routed_qasm,
            "initial_layout": witness.initial_layout,
            "final_layout": witness.final_layout,
        });
    }
    if let Some(witness) = report.phase_estimation_star_witness {
        let steps: Vec<_> = witness
            .steps
            .iter()
            .map(|step| {
                json!({
                    "source_start":step.source_start, "source_end":step.source_end,
                    "output_start":step.output_start, "output_end":step.output_end,
                    "pivot":step.pivot, "halves":step.halves, "tree":step.tree,
                })
            })
            .collect();
        result["phase_estimation_star_witness"] = json!({
            "recovered_qasm":witness.recovered_qasm,
            "prepared_qasm":witness.prepared_qasm,
            "ordered_qasm":witness.ordered_qasm,
            "placed_qasm":witness.placed_qasm,
            "initial_layout":witness.initial_layout,
            "final_layout_before_permutation":witness.final_layout_before_permutation,
            "routed_qasm":witness.routed_qasm,
            "target":witness.target,
            "logical_output_permutation":witness.logical_output_permutation,
            "steps":steps,
        });
    }
    Ok(result)
}

fn main() {
    let stdin = io::stdin();
    let mut stdout = io::BufWriter::new(io::stdout().lock());
    writeln!(stdout, "{}", json!({"ready":true,"tool":"qrust"})).unwrap();
    stdout.flush().unwrap();
    for line in stdin.lock().lines() {
        let result = line.map_err(|e| e.to_string()).and_then(|line| {
            serde_json::from_str::<Value>(&line)
                .map_err(|e| e.to_string())
                .and_then(|v| compile_one(&v))
        });
        let value = match result {
            Ok(value) => value,
            Err(error) => json!({"status":"error","error":error}),
        };
        if writeln!(stdout, "{value}")
            .and_then(|_| stdout.flush())
            .is_err()
        {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request() -> Value {
        json!({
            "qasm":"OPENQASM 2.0; include \"qelib1.inc\"; qreg q[2]; cx q[0], q[1];",
            "topology":"line", "physical_width":2, "n_logical":2, "edges":[[0,1]]
        })
    }

    #[test]
    fn explicit_matching_router_falls_back_on_nonmatching_input() {
        let mut input = request();
        let baseline = compile_one(&input).unwrap();
        assert!(baseline.get("layered_matching_line_selected").is_none());
        input["capture_layered_matching_line"] = json!(true);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires layered_matching_line"));
        input["layered_matching_line"] = json!(true);
        let fallback = compile_one(&input).unwrap();
        assert_eq!(fallback["effective_layered_matching_line"], true);
        assert_eq!(fallback["layered_matching_line_selected"], false);
        assert_eq!(fallback["layered_matching_line_layers"], 0);
        assert_eq!(fallback["layered_matching_line_swaps"], 0);
        assert!(fallback["layered_matching_line_witness"].is_null());
        for key in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
            "phase_gadgets_recovered",
            "encoded_swap_stats",
            "two_qubit_block_stats",
        ] {
            assert_eq!(fallback[key], baseline[key]);
        }
        input["layered_matching_line"] = json!(1);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
    }

    #[test]
    fn sparse_matching_flags_are_opt_in_and_preserve_fallback() {
        let mut input = request();
        let baseline = compile_one(&input).unwrap();
        assert!(baseline.get("effective_partial_matching_sparse").is_none());
        assert!(baseline.get("partial_matching_sparse_witness").is_none());
        input["capture_partial_matching_sparse"] = json!(true);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires partial_matching_sparse"));
        input["partial_matching_sparse"] = json!(true);
        let fallback = compile_one(&input).unwrap();
        assert_eq!(fallback["effective_partial_matching_sparse"], true);
        assert_eq!(fallback["partial_matching_sparse_selected"], false);
        assert_eq!(fallback["partial_matching_sparse_layers"], 0);
        assert_eq!(fallback["partial_matching_sparse_swaps"], 0);
        assert!(fallback["partial_matching_sparse_witness"].is_null());
        for key in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
        ] {
            assert_eq!(fallback[key], baseline[key]);
        }
        input["partial_matching_sparse"] = json!("true");
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
    }

    #[test]
    fn late_fusion_priority_worker_is_typed_opt_in_and_preserves_nonmatching_fallback() {
        let mut input = request();
        let baseline = compile_one(&input).unwrap();
        assert!(baseline.get("effective_prioritize_late_fusion").is_none());
        input["prioritize_late_fusion"] = json!("true");
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
        input["prioritize_late_fusion"] = json!(true);
        input["partial_matching_sparse"] = json!(true);
        let fallback = compile_one(&input).unwrap();
        assert_eq!(fallback["late_fusion_priority_applied"], false);
        for field in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
        ] {
            assert_eq!(fallback[field], baseline[field]);
        }
    }

    #[test]
    fn late_fusion_priority_worker_activates_only_with_admitted_route_and_cleanup() {
        let mut qasm = String::from("OPENQASM 2.0; include \"qelib1.inc\"; qreg q[4];");
        for pairs in [[(0, 2), (3, 1)], [(0, 3), (1, 2)], [(1, 0), (2, 3)]] {
            for step in 0..3 {
                for (a, b) in pairs {
                    let (u, v) = if step == 1 { (b, a) } else { (a, b) };
                    qasm.push_str(&format!(
                        "rz(0.125) q[{b}]; cx q[{u}],q[{v}]; rx(-0.213) q[{a}];"
                    ));
                }
            }
        }
        let mut input = json!({
            "qasm":qasm, "topology":"branch", "physical_width":4, "n_logical":4,
            "edges":[[3,0],[3,1],[3,2]], "partial_matching_sparse":true
        });
        let original = compile_one(&input).unwrap();
        assert_eq!(original["partial_matching_sparse_selected"], true);
        input["prioritize_late_fusion"] = json!(false);
        let disabled = compile_one(&input).unwrap();
        for field in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
        ] {
            assert_eq!(disabled[field], original[field]);
        }
        input["prioritize_late_fusion"] = json!(true);
        let enabled = compile_one(&input).unwrap();
        assert_eq!(enabled["effective_prioritize_late_fusion"], true);
        if enabled["late_fusion_priority_applied"] == true {
            assert_eq!(
                enabled["post_block_fusion_stats"]["budget_prioritized"],
                true
            );
            let optimized = parse_qasm(enabled["out_qasm"].as_str().unwrap()).unwrap();
            let baseline = parse_qasm(original["out_qasm"].as_str().unwrap()).unwrap();
            assert!(optimized.operations.len() < baseline.operations.len());
            assert!(optimized.depth() <= baseline.depth());
        } else {
            assert_eq!(enabled["out_qasm"], original["out_qasm"]);
        }
        assert_eq!(enabled["initial_layout"], original["initial_layout"]);
        assert_eq!(enabled["final_layout"], original["final_layout"]);
        assert_eq!(
            enabled["partial_matching_sparse_swaps"],
            original["partial_matching_sparse_swaps"]
        );
        assert!(
            enabled["numerical_budget"]["charged_error"]
                .as_f64()
                .unwrap()
                <= 1e-9
        );
        input["post_block_fusion"] = json!(false);
        let unavailable = compile_one(&input).unwrap();
        assert_eq!(unavailable["late_fusion_priority_applied"], false);
    }

    #[test]
    fn sparse_lookahead_requires_its_parent_and_preserves_fallback() {
        let mut input = request();
        let default = compile_one(&input).unwrap();
        assert!(default.get("effective_partial_matching_next2").is_none());
        assert!(default.get("partial_matching_next2_selected").is_none());
        input["partial_matching_next2"] = json!(1);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
        input["partial_matching_next2"] = json!(true);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires partial_matching_sparse"));
        input["partial_matching_sparse"] = json!(true);
        for enabled in [false, true] {
            input["partial_matching_next2"] = json!(enabled);
            let fallback = compile_one(&input).unwrap();
            assert_eq!(fallback["effective_partial_matching_next2"], enabled);
            assert_eq!(fallback["partial_matching_next2_selected"], false);
            assert_eq!(fallback["partial_matching_sparse_selected"], false);
            for key in [
                "out_qasm",
                "initial_layout",
                "final_layout",
                "numerical_budget",
            ] {
                assert_eq!(fallback[key], default[key]);
            }
        }
    }

    #[test]
    fn matching_next2_reports_activation_on_a_branching_graph() {
        let mut qasm = String::from("OPENQASM 2.0; include \"qelib1.inc\"; qreg q[4];");
        for pairs in [[(0, 2), (3, 1)], [(0, 3), (1, 2)], [(1, 0), (2, 3)]] {
            for step in 0..3 {
                for (a, b) in pairs {
                    let (u, v) = if step == 1 { (b, a) } else { (a, b) };
                    qasm.push_str(&format!(
                        "rz(0.125) q[{b}]; cx q[{u}],q[{v}]; rx(-0.213) q[{a}];"
                    ));
                }
            }
        }
        let mut input = json!({
            "qasm":qasm, "topology":"branch", "physical_width":4, "n_logical":4,
            "edges":[[3,0],[3,1],[3,2]], "partial_matching_sparse":true
        });
        let ordinary = compile_one(&input).unwrap();
        assert_eq!(ordinary["partial_matching_sparse_selected"], true);
        assert!(ordinary.get("effective_partial_matching_next2").is_none());
        input["partial_matching_next2"] = json!(false);
        let disabled = compile_one(&input).unwrap();
        for field in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "partial_matching_sparse_swaps",
        ] {
            assert_eq!(ordinary[field], disabled[field]);
        }
        input["partial_matching_next2"] = json!(true);
        let enabled = compile_one(&input).unwrap();
        assert_eq!(enabled["effective_partial_matching_next2"], true);
        assert_eq!(enabled["partial_matching_next2_selected"], true);
        assert_eq!(enabled["partial_matching_sparse_layers"], 3);
        assert!(enabled.get("effective_partial_matching_adjoint").is_none());
        input["partial_matching_adjoint"] = json!(false);
        let unchanged = compile_one(&input).unwrap();
        for field in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
        ] {
            assert_eq!(enabled[field], unchanged[field]);
        }
        input["partial_matching_adjoint"] = json!(1);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
        input["partial_matching_adjoint"] = json!(true);
        let portfolio = compile_one(&input).unwrap();
        assert_eq!(portfolio["effective_partial_matching_adjoint"], true);
        assert!(portfolio["partial_matching_adjoint_selected"].is_boolean());
        assert!(portfolio
            .get("effective_partial_matching_adjoint_refinement")
            .is_none());
        input["partial_matching_adjoint_refinement"] = json!(false);
        let unchanged = compile_one(&input).unwrap();
        assert_eq!(
            unchanged["partial_matching_adjoint_refinement_reverse_attempts"],
            0
        );
        for field in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "partial_matching_sparse_swaps",
            "numerical_budget",
        ] {
            assert_eq!(unchanged[field], portfolio[field]);
        }
        input["partial_matching_adjoint_refinement"] = json!(1);
        assert!(compile_one(&input).is_err());
        input["partial_matching_adjoint_refinement"] = json!(true);
        let refined = compile_one(&input).unwrap();
        assert_eq!(
            refined["effective_partial_matching_adjoint_refinement"],
            true
        );
        let attempted = refined["partial_matching_adjoint_refinement_reverse_attempts"]
            .as_u64()
            .unwrap();
        let completed = refined["partial_matching_adjoint_refinement_completed_rounds"]
            .as_u64()
            .unwrap();
        let chosen = refined["partial_matching_adjoint_refinement_selected_round"]
            .as_u64()
            .unwrap();
        assert!((1..=2).contains(&attempted) && chosen <= completed && completed <= attempted);
        assert_eq!(
            refined["partial_matching_adjoint_refinement_selected"],
            chosen > 0
        );
        assert!(refined
            .get("effective_partial_matching_swap_cost")
            .is_none());
        input["partial_matching_swap_cost"] = json!(false);
        let flag_off = compile_one(&input).unwrap();
        for k in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
            "partial_matching_sparse_swaps",
        ] {
            assert_eq!(flag_off[k], refined[k]);
        }
        assert_eq!(flag_off["partial_matching_swap_cost_attempted"], false);
        input["partial_matching_swap_cost"] = json!(true);
        let searched = compile_one(&input).unwrap();
        assert_eq!(searched["partial_matching_swap_cost_attempted"], true);
        assert_eq!(searched["partial_matching_swap_cost_completed"], 4);
        assert!(searched
            .get("effective_partial_matching_carried_beam")
            .is_none());
        let mut extended = input.clone();
        extended["partial_matching_carried_beam"] = json!(false);
        let old = compile_one(&extended).unwrap();
        for k in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
            "partial_matching_sparse_swaps",
        ] {
            assert_eq!(old[k], searched[k]);
        }
        assert_eq!(old["partial_matching_carried_beam_attempted"], false);
        extended["partial_matching_carried_beam"] = json!(true);
        let attempted = compile_one(&extended).unwrap();
        assert_eq!(attempted["partial_matching_carried_beam_completed"], true);
        assert!(
            attempted["partial_matching_carried_beam_finalists"]
                .as_u64()
                .unwrap()
                > 0
        );
        let mut away = extended.clone();
        away["edges"] = json!([[0, 1], [1, 2], [2, 3]]);
        let enabled = compile_one(&away).unwrap();
        away["partial_matching_carried_beam"] = json!(false);
        let disabled = compile_one(&away).unwrap();
        assert_eq!(enabled["partial_matching_carried_beam_attempted"], false);
        for k in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
        ] {
            assert_eq!(enabled[k], disabled[k]);
        }
        assert!(attempted.get("native_depth_transfer").is_none());
        let mut transfer = extended.clone();
        transfer["partial_matching_native_depth_transfer"] = json!(false);
        let regular = compile_one(&transfer).unwrap();
        for k in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
        ] {
            assert_eq!(regular[k], attempted[k]);
        }
        assert_eq!(regular["native_depth_transfer"]["attempted"], false);
        transfer["partial_matching_native_depth_transfer"] = json!(true);
        let screened = compile_one(&transfer).unwrap();
        assert_eq!(screened["native_depth_transfer"]["screened"], true);
        transfer["partial_matching_carried_beam"] = json!(false);
        assert!(compile_one(&transfer)
            .unwrap_err()
            .contains("requires partial_matching_carried_beam"));
        transfer["partial_matching_native_depth_transfer"] = json!(2);
        assert!(compile_one(&transfer)
            .unwrap_err()
            .contains("must be a boolean"));
        extended["partial_matching_carried_beam"] = json!(1);
        assert!(compile_one(&extended)
            .unwrap_err()
            .contains("must be a boolean"));
        extended["partial_matching_carried_beam"] = json!(true);
        extended["partial_matching_swap_cost"] = json!(false);
        assert!(compile_one(&extended)
            .unwrap_err()
            .contains("requires partial_matching_swap_cost"));
        let mut line = input.clone();
        line["edges"] = json!([[0, 1], [1, 2], [2, 3]]);
        let fallback = compile_one(&line).unwrap();
        line["partial_matching_swap_cost"] = json!(false);
        let unchanged_line = compile_one(&line).unwrap();
        assert_eq!(fallback["partial_matching_swap_cost_attempted"], false);
        for k in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
        ] {
            assert_eq!(fallback[k], unchanged_line[k]);
        }
        input["partial_matching_swap_cost"] = json!("true");
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
        input["partial_matching_swap_cost"] = json!(true);
        input["partial_matching_adjoint_refinement"] = json!(false);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires partial_matching_adjoint_refinement"));
        input["partial_matching_adjoint_refinement"] = json!(true);
        input
            .as_object_mut()
            .unwrap()
            .remove("partial_matching_swap_cost");
        input["partial_matching_adjoint"] = json!(false);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires partial_matching_adjoint"));
        input["partial_matching_adjoint"] = json!(true);
        input["partial_matching_adjoint_refinement"] = json!(false);
        input["partial_matching_next2"] = json!(false);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires partial_matching_next2"));
    }

    #[test]
    fn phase_tree_routing_is_a_typed_explicit_option() {
        let mut input = request();
        input["phase_tree_routing"] = json!(true);
        assert_eq!(
            compile_one(&input).unwrap()["effective_phase_tree_routing"],
            true
        );
        input["phase_tree_routing"] = json!(1);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
    }

    #[test]
    fn parity_twine_is_typed_opt_in_and_preserves_unsupported_input() {
        let mut input = request();
        assert!(compile_one(&input)
            .unwrap()
            .get("effective_phase_tree_parity_twine")
            .is_none());
        input["phase_tree_parity_twine"] = json!("true");
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
        input["phase_tree_parity_twine"] = json!(true);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires phase_tree_native_qft"));
        let baseline = compile_one(&request()).unwrap();
        input["phase_tree_native_qft"] = json!(true);
        input["phase_tree_parity_twine"] = json!(true);
        let fallback = compile_one(&input).unwrap();
        assert_eq!(fallback["effective_phase_tree_parity_twine"], true);
        assert_eq!(fallback["phase_tree_parity_twine_selected"], false);
        assert!(fallback["phase_tree_parity_twine_pairs"].is_null());
        for key in [
            "out_qasm",
            "initial_layout",
            "final_layout",
            "numerical_budget",
        ] {
            assert_eq!(fallback[key], baseline[key]);
        }
    }

    #[test]
    fn routing_sweep_limit_only_appears_on_positive_explicit_requests() {
        let mut input = request();
        assert!(compile_one(&input).unwrap()["effective_search"]
            .get("routing_forward_sweep_limit")
            .is_none());
        for invalid in [json!(0), json!(-1), json!(2.0), json!(null), json!("1")] {
            input["routing_forward_sweep_limit"] = invalid;
            assert!(compile_one(&input)
                .unwrap_err()
                .contains("routing_forward_sweep_limit must be a positive integer"));
        }
        input["routing_forward_sweep_limit"] = json!(2);
        let response = compile_one(&input).unwrap();
        assert_eq!(
            response["effective_search"]["routing_forward_sweep_limit"],
            json!(2)
        );
    }

    #[test]
    fn block_lookahead_accepts_only_registered_explicit_scopes() {
        let mut input = request();
        assert!(compile_one(&input).unwrap()["effective_search"]
            .get("routing_block_lookahead")
            .is_none());
        for mode in ["beam", "both"] {
            input["routing_block_lookahead"] = json!(mode);
            assert_eq!(
                compile_one(&input).unwrap()["effective_search"]["routing_block_lookahead"],
                json!(mode)
            );
        }
        for invalid in [
            Value::Null,
            json!(false),
            json!(1),
            json!("layout"),
            json!(""),
        ] {
            input["routing_block_lookahead"] = invalid;
            assert!(compile_one(&input)
                .unwrap_err()
                .contains("routing_block_lookahead must be beam or both"));
        }
    }

    #[test]
    fn default_sweep_budget_preserves_output_and_report() {
        let mut input = request();
        input["qasm"] = json!("OPENQASM 2.0; include \"qelib1.inc\"; qreg q[4]; cx q[0], q[3]; cx q[0], q[1]; cx q[1], q[3]; cx q[0], q[2];");
        input["edges"] = json!([[0, 1], [1, 2], [2, 3]]);
        input["n_logical"] = json!(4);
        input["physical_width"] = json!(4);
        let mut default = compile_one(&input).unwrap();
        input["routing_forward_sweep_limit"] = json!(4);
        let mut capped = compile_one(&input).unwrap();
        assert_eq!(
            capped["effective_search"]
                .as_object_mut()
                .unwrap()
                .remove("routing_forward_sweep_limit"),
            Some(json!(4))
        );
        for result in [&mut default, &mut capped] {
            for key in ["compile_ns", "parse_ns"] {
                result.as_object_mut().unwrap().remove(key);
            }
        }
        assert_eq!(default, capped);
    }

    #[test]
    fn phase_tree_and_sweep_cap_share_the_same_compilation_pipeline() {
        let mut input = request();
        input["n_logical"] = json!(3);
        input["physical_width"] = json!(3);
        input["edges"] = json!([[0, 1], [1, 2]]);
        input["profile_passes"] = json!(true);
        input["phase_tree_routing"] = json!(true);
        input["routing_forward_sweep_limit"] = json!(1);

        for (body, expect_beam) in [
            (
                "h q[0]; cu1(0.3) q[1],q[0]; h q[1]; cu1(0.4) q[2],q[0]; cu1(0.5) q[2],q[1]; h q[2];",
                false,
            ),
            ("h q[0]; cx q[0],q[2]; h q[1]; cx q[2],q[1];", true),
        ] {
            input["qasm"] = json!(format!(
                "OPENQASM 2.0; include \"qelib1.inc\"; qreg q[3]; {body}"
            ));
            let output = compile_one(&input).unwrap();
            assert_eq!(output["effective_phase_tree_routing"], true);
            assert_eq!(
                output["effective_search"]["routing_forward_sweep_limit"],
                json!(1)
            );
            let stages = output["pass_diagnostics"].as_array().unwrap();
            let ran = |name| stages.iter().any(|entry| entry["pass"] == name);
            assert!(ran("PhaseTreeAttempt"));
            assert_eq!(ran("BeamSabrePass"), expect_beam);
        }
    }

    #[test]
    fn numeric_block_option_is_typed_and_idle_on_a_fallback_route() {
        let mut input = request();
        input["phase_tree_routing"] = json!(true);
        let mut baseline = compile_one(&input).unwrap();
        assert!(baseline.get("phase_tree_selected").is_none());
        input["phase_tree_skip_numeric_blocks"] = json!(1);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
        input["phase_tree_skip_numeric_blocks"] = json!(true);
        let mut result = compile_one(&input).unwrap();
        for (key, expected) in [
            ("effective_phase_tree_skip_numeric_blocks", json!(true)),
            ("phase_tree_selected", json!(false)),
            ("phase_tree_numeric_blocks_skipped", json!(0)),
        ] {
            assert_eq!(result.as_object_mut().unwrap().remove(key), Some(expected));
        }
        for record in [&mut result, &mut baseline] {
            record.as_object_mut().unwrap().remove("compile_ns");
            record.as_object_mut().unwrap().remove("parse_ns");
        }
        assert_eq!(baseline, result);
    }

    #[test]
    fn edge_difference_opt_in_requires_tree_routing_and_identifies_fallbacks() {
        let mut input = request();
        let original = compile_one(&input).unwrap();
        assert!(original.get("phase_tree_difference_selected").is_none());
        input["phase_tree_difference"] = json!(1);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("must be a boolean"));
        input["phase_tree_difference"] = json!(true);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires phase_tree_routing"));
        input["phase_tree_routing"] = json!(true);
        let out = compile_one(&input).unwrap();
        assert_eq!(out["effective_phase_tree_difference"], true);
        assert_eq!(out["phase_tree_difference_selected"], false);
        assert_eq!(out["phase_tree_difference_cx"], 0);
    }

    #[test]
    fn line_schedule_is_explicit_and_reports_its_ordinary_fallback() {
        let mut input = request();
        assert!(compile_one(&input)
            .unwrap()
            .get("phase_tree_line_selected")
            .is_none());
        input["phase_tree_line_schedule"] = json!(true);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires phase_tree_routing"));
        input["phase_tree_routing"] = json!(true);
        let out = compile_one(&input).unwrap();
        assert_eq!(out["effective_phase_tree_line_schedule"], true);
        assert_eq!(out["phase_tree_line_selected"], false);
        assert_eq!(out["phase_tree_line_cx"], 0);
    }

    #[test]
    fn depth_placement_requires_difference_mode_and_reports_an_idle_control() {
        let mut input = request();
        input["phase_tree_routing"] = json!(true);
        input["phase_tree_difference_depth"] = json!(true);
        assert!(compile_one(&input)
            .unwrap_err()
            .contains("requires phase_tree_difference"));
        input["phase_tree_difference"] = json!(true);
        let out = compile_one(&input).unwrap();
        assert_eq!(out["effective_phase_tree_difference_depth"], true);
        assert_eq!(out["phase_tree_difference_depth_selected"], false);
        assert!(out["phase_tree_difference_root"].is_null());
        assert!(out["phase_tree_difference_two_qubit_depth"].is_null());
        input
            .as_object_mut()
            .unwrap()
            .remove("phase_tree_difference_depth");
        let out = compile_one(&input).unwrap();
        assert!(out.get("phase_tree_difference_depth_selected").is_none());
    }

    #[test]
    fn block_synthesis_override_has_strict_types_and_effective_metadata() {
        for bad in [json!("false"), json!(0), Value::Null] {
            let mut input = request();
            input["two_qubit_block_synthesis"] = bad;
            assert!(compile_one(&input)
                .unwrap_err()
                .contains("must be a boolean"));
        }
        for enabled in [false, true] {
            let mut input = request();
            input["two_qubit_block_synthesis"] = json!(enabled);
            let result = compile_one(&input).unwrap();
            assert_eq!(result["two_qubit_block_synthesis"], json!(enabled));
            assert_eq!(!result["two_qubit_block_stats"].is_null(), enabled);
            assert_eq!(result["pass_diagnostics"], json!([]));
        }
        assert_eq!(
            compile_one(&request()).unwrap()["two_qubit_block_synthesis"],
            json!(true)
        );
    }

    #[test]
    fn refinement_controls_reject_non_booleans_and_record_explicit_values() {
        for field in [
            "recover_phase_gadgets",
            "commute_diagonal",
            "post_block_fusion",
            "encoded_swap_recognition",
            "clifford_simplification",
        ] {
            for bad in [json!("false"), json!(0), Value::Null] {
                let mut input = request();
                input[field] = bad;
                assert!(compile_one(&input)
                    .unwrap_err()
                    .contains("must be a boolean"));
            }
            for enabled in [false, true] {
                let mut input = request();
                input[field] = json!(enabled);
                let result = compile_one(&input).unwrap();
                let effective = if field == "commute_diagonal" {
                    &result["effective_search"][field]
                } else {
                    &result[field]
                };
                assert_eq!(effective, &json!(enabled));
            }
        }
    }
}
