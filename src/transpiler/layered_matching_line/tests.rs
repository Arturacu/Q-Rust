use super::route;
use crate::backend::Backend;
use crate::ir::{Circuit, GateType, Operation};
use crate::simulator::{circuit_to_unitary, extract_logical_unitary};

fn local(name: GateType, q: usize, theta: f64) -> Operation {
    Operation::Gate {
        name,
        qubits: vec![q],
        params: vec![theta],
    }
}

fn entangler(a: usize, b: usize) -> Operation {
    Operation::Gate {
        name: GateType::CX,
        qubits: vec![a, b],
        params: vec![],
    }
}

pub(super) fn example() -> Circuit {
    // Each pair appears in both directions. Operations on the two disjoint
    // pairs within each matching are interleaved in the source.
    let mut c = Circuit::new(4, 1);
    c.add_op(local(GateType::RX, 2, -0.247));
    for pairs in [[(0, 2), (3, 1)], [(0, 3), (1, 2)], [(1, 0), (2, 3)]] {
        for step in 0..3 {
            for &(a, b) in &pairs {
                c.add_op(local(GateType::RZ, b, 0.125 * (1 + a) as f64));
                c.add_op(if step == 1 {
                    entangler(b, a)
                } else {
                    entangler(a, b)
                });
                c.add_op(local(GateType::RX, a, -0.213 * (1 + step + b) as f64));
            }
        }
    }
    c.add_op(local(GateType::RZ, 3, 0.317));
    c
}

fn shuffled_path() -> Backend {
    let mut b = Backend::new("shuffled path", 4);
    b.set_coupling_map([(1, 3), (3, 1), (3, 0), (0, 3), (0, 2), (2, 0)]);
    b
}

#[test]
fn full_unitary_uses_returned_endpoints_on_a_shuffled_path() {
    let src = example();
    let backend = shuffled_path();
    let result = route(&src, &backend, true).expect("three matching layers on a path");
    assert_eq!(result.layers, 3);
    assert!(result.swaps > 0);
    assert_eq!(result.circuit.num_cbits, src.num_cbits);
    assert_eq!(
        result.circuit.operations.len(),
        src.operations.len() + 3 * result.swaps
    );
    for op in &result.circuit.operations {
        if let Operation::Gate {
            name: GateType::CX,
            qubits,
            ..
        } = op
        {
            assert!(backend.has_directed_edge(qubits[0], qubits[1]));
        }
    }
    for map in [&result.initial, &result.final_map] {
        let mut sorted = map.to_vec();
        sorted.sort_unstable();
        assert_eq!(sorted, vec![0, 1, 2, 3]);
    }
    let exact = circuit_to_unitary(&src);
    let routed = circuit_to_unitary(&result.circuit);
    let decoded = extract_logical_unitary(&routed, 4, &result.initial, &result.final_map);
    assert!((&decoded - &exact).norm() < 1e-12);
    let mut wrong = result.final_map.clone();
    wrong.swap(0, 1);
    let wrong_output = extract_logical_unitary(&routed, 4, &result.initial, &wrong);
    assert!((&wrong_output - &exact).norm() > 1e-3);
    let mut wrong = result.initial.clone();
    wrong.swap(1, 3);
    let wrong_input = extract_logical_unitary(&routed, 4, &wrong, &result.final_map);
    assert!((&wrong_input - &exact).norm() > 1e-3);

    let plain = route(&src, &backend, false).unwrap();
    assert!(result.witness.is_some() && plain.witness.is_none());
    assert_eq!(plain.circuit, result.circuit);
    assert_eq!(plain.initial, result.initial);
    assert_eq!(plain.final_map, result.final_map);
}

#[test]
fn retains_ordinary_routing_for_ineligible_graphs_and_streams() {
    let c = example();
    let mut graph = shuffled_path();
    graph.set_coupling_map([(0, 1), (1, 0), (1, 2), (2, 1), (2, 3)]);
    assert!(route(&c, &graph, false).is_none());
    graph.set_coupling_map([(0, 1), (1, 0), (0, 2), (2, 0), (0, 3), (3, 0)]);
    assert!(route(&c, &graph, false).is_none());
    assert!(route(&c, &Backend::linear(5), false).is_none());

    let graph = shuffled_path();
    for unsupported in [
        Operation::Gate {
            name: GateType::H,
            qubits: vec![0],
            params: vec![],
        },
        Operation::Barrier { qubits: vec![1, 3] },
        Operation::Measure { qubit: 0, cbit: 0 },
        local(GateType::RZ, 2, f64::NAN),
        entangler(0, 1), // Alters the required repeated-block structure.
    ] {
        let mut bad = c.clone();
        bad.add_op(unsupported);
        assert!(route(&bad, &graph, false).is_none());
    }
    let mut one_pair = Circuit::new(4, 0);
    one_pair.add_op(local(GateType::RX, 0, 0.5));
    one_pair.add_op(local(GateType::RZ, 1, 0.25));
    for _ in 0..6 {
        one_pair.add_op(entangler(0, 1));
    }
    assert!(route(&one_pair, &graph, false).is_none());
}

#[test]
fn public_lowering_returns_the_mapped_operator_and_auditable_route() {
    use crate::transpiler::{transpile, transpile_with_report, TranspilerConfig};
    let src = example();
    let mut cfg = TranspilerConfig::builder()
        .optimization_level(3)
        .backend(shuffled_path())
        .target_basis(["u", "cx"])
        .layered_matching_line(true)
        .build();
    let plain = transpile(&src, Some(cfg.clone())).unwrap();
    cfg.capture_layered_matching_line = true;
    let (native, report) = transpile_with_report(&src, Some(cfg)).unwrap();
    assert_eq!(native, plain);
    let (layers, swaps) = report.layered_matching_line.unwrap();
    assert_eq!(layers, 3);
    assert!(swaps > 0);
    let raw = report.layered_matching_line_witness.unwrap();
    assert_eq!(raw.physical_path, vec![1, 3, 0, 2]);
    assert_eq!(raw.layer_tokens.len(), layers);
    assert_eq!(
        raw.routed_qasm,
        route(&src, &shuffled_path(), false)
            .unwrap()
            .circuit
            .to_qasm(None)
    );
    let source = circuit_to_unitary(&src);
    let output = extract_logical_unitary(
        &circuit_to_unitary(&native),
        4,
        &report.initial_layout.unwrap(),
        &report.final_layout.unwrap(),
    );
    let overlap = (source.adjoint() * &output).trace();
    let phase = overlap / overlap.norm();
    assert!((&output - source * phase).norm() < 1e-7);
}

#[test]
fn matching_route_is_unchanged_when_the_phase_tree_line_is_enabled() {
    use crate::transpiler::{transpile_with_report, TranspilerConfig};
    let src = example();
    let mut cfg = TranspilerConfig::builder()
        .optimization_level(3)
        .backend(shuffled_path())
        .target_basis(["u", "cx"])
        .layered_matching_line(true)
        .build();
    cfg.recover_phase_gadgets = true;
    let base = transpile_with_report(&src, Some(cfg.clone())).unwrap();
    assert!(base.1.layered_matching_line.is_some());
    cfg.phase_tree_routing = true;
    cfg.phase_tree_difference = true;
    cfg.phase_tree_line_schedule = true;
    assert_eq!(base, transpile_with_report(&src, Some(cfg)).unwrap());
}

#[test]
fn sparse_matching_public_route_preserves_the_mapped_operator() {
    for next2 in [false, true] {
        assert_sparse_mapped_operator(next2);
    }
}

fn assert_sparse_mapped_operator(next2: bool) {
    use crate::transpiler::{transpile_with_report, TranspilerConfig};
    let src = example();
    let mut graph = Backend::new("branch", 4);
    graph.set_coupling_map([(3, 0), (0, 3), (3, 1), (1, 3), (3, 2), (2, 3)]);
    let mut cfg = TranspilerConfig::builder()
        .optimization_level(3)
        .backend(graph)
        .target_basis(["u", "cx"])
        .layered_matching_line(true)
        .partial_matching_sparse(true)
        .partial_matching_next2(next2)
        .build();
    let (native, report) = transpile_with_report(&src, Some(cfg.clone())).unwrap();
    assert!(report.layered_matching_line.is_none());
    let (layers, swaps) = report.partial_matching_sparse.unwrap();
    assert_eq!(layers, 3);
    assert!(swaps > 0 && report.partial_matching_sparse_witness.is_none());
    cfg.capture_partial_matching_sparse = true;
    let (captured, captured_report) = transpile_with_report(&src, Some(cfg)).unwrap();
    let raw = captured_report.partial_matching_sparse_witness.unwrap();
    assert_eq!(captured, native);
    assert_eq!(raw.initial_layout, vec![0, 1, 2, 3]);
    let raw_circuit = crate::parser::parse_qasm(&raw.routed_qasm).unwrap();
    for (circuit, initial, end) in [
        (&raw_circuit, &raw.initial_layout, &raw.final_layout),
        (
            &native,
            report.initial_layout.as_ref().unwrap(),
            report.final_layout.as_ref().unwrap(),
        ),
    ] {
        let source = circuit_to_unitary(&src);
        let output = extract_logical_unitary(&circuit_to_unitary(circuit), 4, initial, end);
        let overlap = (source.adjoint() * &output).trace();
        let phase = overlap / overlap.norm();
        assert!((&output - source * phase).norm() < 1e-7);
    }
}

#[test]
fn sparse_flag_preserves_existing_path_output_and_report() {
    use crate::transpiler::{transpile_with_report, TranspilerConfig};
    let c = example();
    let mut cfg = TranspilerConfig::builder()
        .optimization_level(3)
        .backend(shuffled_path())
        .target_basis(["u", "cx"])
        .layered_matching_line(true)
        .build();
    let baseline = transpile_with_report(&c, Some(cfg.clone())).unwrap();
    cfg.partial_matching_sparse = true;
    cfg.capture_partial_matching_sparse = true;
    assert_eq!(
        baseline,
        transpile_with_report(&c, Some(cfg.clone())).unwrap()
    );
    cfg.partial_matching_next2 = true;
    assert_eq!(baseline, transpile_with_report(&c, Some(cfg)).unwrap());
}

#[test]
fn sparse_admission_excludes_asymmetric_disconnected_and_dense_targets() {
    let c = example();
    let mut graph = Backend::new("asymmetric branch", 4);
    graph.set_coupling_map([(0, 1), (1, 0), (0, 2), (2, 0), (0, 3)]);
    assert!([false, true]
        .into_iter()
        .all(|next2| super::sparse::route(&c, &graph, next2).is_none()));
    assert!([false, true].into_iter().all(|next2| super::sparse::route(
        &c,
        &shuffled_path(),
        next2
    )
    .is_none()));
    let mut wider = example();
    wider.num_qubits = 6;
    let mut disconnected = Backend::new("two components", 6);
    disconnected.set_coupling_map(
        [(0, 1), (0, 2), (0, 3), (4, 5)]
            .into_iter()
            .flat_map(|(a, b)| [(a, b), (b, a)]),
    );
    assert!([false, true].into_iter().all(|next2| super::sparse::route(
        &wider,
        &disconnected,
        next2
    )
    .is_none()));
    let mut dense = Backend::new("wide star", 6);
    dense.set_coupling_map((1..6).flat_map(|v| [(0, v), (v, 0)]));
    assert!([false, true]
        .into_iter()
        .all(|next2| super::sparse::route(&wider, &dense, next2).is_none()));
}
