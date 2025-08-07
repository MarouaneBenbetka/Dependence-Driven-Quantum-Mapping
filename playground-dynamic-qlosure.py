
import networkx as nx
from collections import deque
from src.qlosure.python.dynamic.dag import build_dag, extract_multi_qubit_dag
from hardware.src.load_backend import load_backend_edges
from src.qlosure.python.dynamic.routing import Qlosure
from src.qlosure.python.dynamic.backend import QuantumBackend
from src.qlosure.python.dynamic.token_swapping import solve_token_swapping, relax_problem

from qiskit import QuantumCircuit, transpile
from qiskit.circuit.controlflow import IfElseOp

# Create a quantum circuit with 5 qubits and 5 classical bits
qc = QuantumCircuit(5, 5)

# Initial gates
qc.h(0)
qc.cx(0, 1)
qc.cx(1, 2)
qc.cx(3, 4)
qc.cx(2, 4)
qc.cx(0, 3)


# Measure qubits needed for the conditional
qc.measure(0, 0)
qc.measure(1, 1)

# Define the if and else bodies
true_body = QuantumCircuit(5)
true_body.x(3)

false_body = QuantumCircuit(5)
false_body.z(3)

# Create the if-else operation
ifelse_op = IfElseOp((qc.clbits[0], True), true_body, false_body)


for_body = QuantumCircuit(5, 5)
for_body.h(4)  # Example operation in the for loop body
for_body.cx(4, 0)
for_body.cx(2, 3)
for_body.cx(1, 4)


# Add the for loop to the main circuit
qc.for_loop(range(3), None, for_body, qc.qubits, qc.clbits)

# Final measurement
qc.measure(3, 3)


dag = build_dag(qc)
dag2q = extract_multi_qubit_dag(dag)
edges = load_backend_edges("ibm_sherbrooke")
backend = QuantumBackend(edges)
poly_mapper = Qlosure(backend)


poly_mapper.run(dag, dag2q)
