from hardware.src.load_backend import load_backend_edges
from src.qlosure.python.dynamic.token_swapping import solve_token_swapping, relax_problem, verify_schedule


edges = load_backend_edges("ibm_sherbrooke")

initial_mapping = {i: i for i in range(127)}

target_mapping = {i: i for i in range(127)}
target_mapping[0] = 10
target_mapping[1] = 0
target_mapping[10] = 1


schedule, swaps = solve_token_swapping(coupling_edges=edges,
                                       initial_mapping=initial_mapping,
                                       target_mapping=target_mapping,
                                       max_depth=10,
                                       verbose=True)


if schedule is None:
    print("No solution up to depth 10.")
else:
    for d, swaps in enumerate(schedule):
        print(f"  depth {d}: {swaps}")

    ok = verify_schedule(edges, initial_mapping,
                         target_mapping, schedule, verbose=True)
    print("\nSchedule is", "VALID ✅" if ok else "INVALID ❌")
