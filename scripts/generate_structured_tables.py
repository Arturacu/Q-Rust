"""Regenerate the binary gate templates used by the structured transpiler."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import itertools
import math
from pathlib import Path
import struct


QISKIT_VERSION = "2.5.2"
MIN_WIDTH = 3
MAX_WIDTH = 24
DIRTY_MAX_CONTROLS = 12
TABLE_DIR = Path(__file__).resolve().parents[1] / "src" / "transpiler"
LEAF_GATES = frozenset("h x y z s sdg t tdg sx sxdg rx ry rz cx rzz id u3".split())

# QASM name and parameter count, indexed by the Grover record opcode.
GROVER_KINDS = (
    ("h", 0), ("x", 0), ("cx", 0), ("t", 0), ("tdg", 0),
    ("rx", 1), ("ry", 1), ("rz", 1), ("u3", 3), ("s", 0),
    ("sdg", 0), ("sx", 0), ("z", 0),
)
GROVER_CODES = {name: (i, count) for i, (name, count) in enumerate(GROVER_KINDS)}
WALK_CODES = {
    "h": 1, "x": 2, "cx": 3, "t": 4, "tdg": 5, "rx": 6,
    "rz": 7, "u3": 8, "s": 9, "sdg": 10, "sx": 11,
}
DYADIC_PI = {math.ldexp(math.pi, -shift): shift for shift in range(64)}


@dataclass(frozen=True)
class Gate:
    name: str
    wires: tuple[int, ...]
    params: tuple[float, ...] = ()


def flatten(circuit, mapping=None):
    """Inline local definitions in their instruction and operand order."""
    if mapping is None:
        mapping = range(circuit.num_qubits)
    for item in circuit.data:
        operation = item.operation
        wires = tuple(mapping[circuit.find_bit(wire).index] for wire in item.qubits)
        name = operation.name
        if name == "sxdg":
            # SX† and RX(-pi/2) differ only by a global phase.
            yield Gate("rx", wires, (-math.pi / 2,))
        elif name in LEAF_GATES or name == "u":
            yield Gate("u3" if name == "u" else name, wires, tuple(map(float, operation.params)))
        elif operation.definition is not None:
            yield from flatten(operation.definition, wires)
        else:
            raise ValueError(f"Missing local definition for {name}")


def grover_records(gates, palette):
    records = bytearray()
    for gate in gates:
        opcode, count = GROVER_CODES[gate.name]
        if len(gate.params) != count or len(gate.wires) != (2 if gate.name == "cx" else 1):
            raise ValueError(f"Unexpected Grover template gate {gate}")
        if any(not 0 <= wire < MAX_WIDTH for wire in gate.wires):
            raise ValueError(f"Grover template wire out of range {gate}")
        records.extend((opcode, gate.wires[0], gate.wires[1] if gate.name == "cx" else 255))
        for value in gate.params:
            encoded = struct.pack(">d", value)
            index = palette.setdefault(encoded, len(palette))
            records.extend(struct.pack(">H", index))
    return records


def grover_table(patterns):
    palette = {}
    offsets = [0]
    records = bytearray()
    for gates in patterns:
        records.extend(grover_records(gates, palette))
        offsets.append(len(records))
    header = struct.pack(f">H{len(offsets)}I", len(palette), *offsets)
    return header + b"".join(palette) + records


def reflection_patterns():
    from qiskit import AncillaRegister, QuantumCircuit, QuantumRegister
    from qiskit.circuit.library import grover_operator
    from qiskit.synthesis import synth_mcx_noaux_hp24

    for width in range(MIN_WIDTH, MAX_WIDTH + 1):
        data = QuantumRegister(width - 1, "data")
        flag = AncillaRegister(1, "flag")
        oracle = QuantumCircuit(data, flag)
        oracle.mcp(math.pi, data, flag[0])
        prefix = [Gate("h", (wire,)) for wire in range(width - 1)]
        prefix.append(Gate("x", (width - 1,)))
        yield itertools.chain(prefix, flatten(grover_operator(oracle)))
        yield flatten(synth_mcx_noaux_hp24(width - 1))


def borrowed_patterns():
    from qiskit.synthesis import synth_mcx_n_dirty_i15

    for controls in range(2, DIRTY_MAX_CONTROLS + 1):
        circuit = synth_mcx_n_dirty_i15(controls, relative_phase=False, action_only=False)
        borrowed = circuit.num_qubits - controls - 1
        if not 0 <= borrowed <= controls - 1:
            raise ValueError(f"Unexpected borrowed-wire count for {controls} controls")
        yield flatten(circuit)


def walk_record(gate):
    if gate.name == "u3":
        if len(gate.params) != 3 or tuple(angle.hex() for angle in gate.params[:2]) != ("0x0.0p+0",) * 2:
            raise ValueError(f"Expected a dyadic phase gate, got {gate}")
        angle = gate.params[2]
    elif gate.name in ("rx", "rz"):
        (angle,) = gate.params
    else:
        if gate.params:
            raise ValueError(f"Expected a fixed gate, got {gate}")
        angle = 0.0
    if angle == 0.0 and gate.params:
        raise ValueError(f"Unexpected zero-angle record {gate}")
    if len(gate.wires) != (2 if gate.name == "cx" else 1):
        raise ValueError(f"Unexpected walk template gate {gate}")
    encoded_angle = 0 if angle == 0.0 else 1 + DYADIC_PI[abs(angle)] + 128 * (angle < 0.0)
    return bytes(
        (WALK_CODES[gate.name], gate.wires[0], gate.wires[1] if gate.name == "cx" else 255, encoded_angle)
    )


def walk_table():
    from qiskit import QuantumCircuit

    offsets = [0]
    records = bytearray()
    for controls in range(2, MAX_WIDTH):
        circuit = QuantumCircuit(controls + 1)
        circuit.mcx(list(range(controls)), controls)
        for gate in flatten(circuit):
            records.extend(walk_record(gate))
        offsets.append(len(records))
    return struct.pack(f">{len(offsets)}I", *offsets) + records


def generate():
    import qiskit

    if qiskit.__version__ != QISKIT_VERSION:
        raise ValueError(f"Require Qiskit {QISKIT_VERSION}, got {qiskit.__version__}")
    return {
        "structured_grover_patterns.bin": grover_table(reflection_patterns()),
        "structured_grover_dirty.bin": grover_table(borrowed_patterns()),
        "structured_walk_mcx.bin": walk_table(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="Directory for generated files or comparison inputs")
    parser.add_argument("--check", action="store_true", help="Compare bytes against existing tables")
    args = parser.parse_args()
    if not args.check and args.output_dir is None:
        parser.error("Generation requires --output-dir")
    directory = args.output_dir if args.output_dir is not None else TABLE_DIR
    tables = generate()
    if not args.check:
        directory.mkdir(parents=True, exist_ok=True)
        for name in tables:
            if (directory / name).exists():
                raise FileExistsError(directory / name)
    mismatches = []
    for name, data in tables.items():
        target = directory / name
        if args.check:
            if not target.is_file() or target.read_bytes() != data:
                mismatches.append(name)
                continue
        else:
            with target.open("xb") as stream:
                stream.write(data)
        print(f"{sha256(data).hexdigest()}  {name}")
    if mismatches:
        parser.exit(1, "Table bytes differ or are missing: " + ", ".join(mismatches) + "\n")


if __name__ == "__main__":
    main()
