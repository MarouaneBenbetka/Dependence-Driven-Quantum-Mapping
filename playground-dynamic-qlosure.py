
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
qc = QuantumCircuit(127, 127)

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


for_body = QuantumCircuit(127, 127)
for_body.h(4)  # Example operation in the for loop body
for_body.cx(4, 0)
for_body.cx(2, 3)
for_body.cx(1, 4)
for_body.cx(1, 2)

# Add the for loop to the main circuit
qc.for_loop(range(3), None, for_body, qc.qubits, qc.clbits)

# Final measurement
qc.measure(3, 3)

# Create a simple if operation (no else clause)
if_body = QuantumCircuit(127, 127)
if_body.y(4)
if_body.cx(4, 2)
if_body.cx(1, 4)
if_body.cx(1, 25)

# Add the if operation to the circuit
qc.if_test((qc.clbits[2], True), if_body, qc.qubits, qc.clbits)

# Create an if-else operation using IfElseOp
if_else_body = QuantumCircuit(127, 127)
if_else_body.x(2)
if_else_body.cx(2, 1)
if_else_body.cx(0, 2)

else_body = QuantumCircuit(127, 127)
else_body.z(1)
else_body.cx(1, 0)
else_body.cx(3, 1)

# Add the if-else operation to the circuit using IfElseOp
if_else_op = IfElseOp((qc.clbits[1], True),
                      if_else_body, else_body)
qc.append(if_else_op, qc.qubits, qc.clbits)

# Create a for loop body that contains an if-else operation
for_body_with_if_else = QuantumCircuit(127, 127)

# Create the if body inside the for loop
if_body_in_for = QuantumCircuit(127, 127)
if_body_in_for.h(3)
if_body_in_for.cx(3, 18)
if_body_in_for.cx(1, 10)

# Create the else body inside the for loop
else_body_in_for = QuantumCircuit(127, 127)
else_body_in_for.z(1)
else_body_in_for.cx(1, 7)
else_body_in_for.cx(3, 20)

# Add the if-else operation inside the for loop body
if_else_op_in_for = IfElseOp((qc.clbits[0], True),
                             if_body_in_for, else_body_in_for)
for_body_with_if_else.append(
    if_else_op_in_for, for_body_with_if_else.qubits, for_body_with_if_else.clbits)

# Add the for loop with if-else inside to the main circuit
qc.for_loop(range(2), None, for_body_with_if_else, qc.qubits, qc.clbits)

# Final measurement
qc.measure(3, 3)

qc.cx(0, 1)
qc.cx(1, 2)


# # --------------
# qc = QuantumCircuit(127, 127)
# qc.h(0)
# qc.cx(0, 1)
# qc.measure(0, 0)

# if_body = QuantumCircuit(127, 127)
# if_body.h(1)
# if_body.cx(1, 2)

# loop_body = QuantumCircuit(127, 127)

# loop_body.append(if_body, if_body.qubits,
#                  if_body.clbits)

# qc.for_loop(range(3), None, loop_body, qc.qubits, qc.clbits)


dag = build_dag(qc)
dag2q = extract_multi_qubit_dag(dag)
edges = load_backend_edges("ibm_sherbrooke")
backend = QuantumBackend(edges)
poly_mapper = Qlosure(backend)


poly_mapper.run(dag, dag2q, verbose=True)
