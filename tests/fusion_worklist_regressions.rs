//! Contracts for scheduling one-qubit fusions under a shared numerical budget.
use q_rust::ir::{Circuit, GateType, Operation};
use q_rust::transpiler::numerical_policy::{NumericalBudget, CIRCUIT_ERROR_ALLOWANCE};
use q_rust::transpiler::optimization::GateFusionPass;
use q_rust::transpiler::pass::Pass;
use q_rust::transpiler::property_set::PropertySet;

fn u(wire: usize, angles: [f64; 3]) -> Operation {
    Operation::Gate {
        name: GateType::U,
        qubits: vec![wire],
        params: angles.to_vec(),
    }
}

#[test]
fn an_earlier_rejection_is_revisited_after_a_later_fusion() {
    let mut circuit = Circuit::new(2, 0);
    circuit.add_op(u(0, [0.7, -1.2, 2.3]));
    circuit.add_op(u(0, [-0.6, 0.8, -2.1]));
    circuit.add_op(u(1, [0.0; 3]));
    circuit.add_op(u(1, [0.0; 3]));

    // Only the roundoff guard for one exact (zero-residual) fusion remains.
    // The first pair is rejected, the second fuses, and the new sweep retries
    // the unchanged first pair. Rejection counts are observable in reports.
    let mut properties = PropertySet::new();
    properties.insert(
        "numerical_budget",
        NumericalBudget {
            charged_error: CIRCUIT_ERROR_ALLOWANCE - 96.0 * f64::EPSILON,
            ..Default::default()
        },
    );
    let result = GateFusionPass.run(&circuit, &mut properties);
    let final_budget = properties
        .get::<NumericalBudget>("numerical_budget")
        .unwrap();
    assert_eq!(result.operations.len(), 3);
    assert_eq!((final_budget.accepted, final_budget.rejected), (1, 2));
}

#[test]
fn fusion_on_one_wire_stops_at_a_barrier_on_another_wire() {
    let mut circuit = Circuit::new(2, 0);
    for _ in 0..4 {
        circuit.add_op(u(0, [0.5, 0.7, 0.9]));
    }
    circuit.add_op(Operation::Barrier { qubits: vec![1] });
    for _ in 0..3 {
        circuit.add_op(u(0, [-0.3, 0.4, 0.8]));
    }
    let mut properties = PropertySet::new();
    let result = GateFusionPass.run(&circuit, &mut properties);
    assert_eq!(result.operations.len(), 3);
    assert_eq!(result.operations[1], Operation::Barrier { qubits: vec![1] });
    assert_eq!(
        properties
            .get::<NumericalBudget>("numerical_budget")
            .unwrap()
            .accepted,
        5
    );
}
