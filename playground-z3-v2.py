from z3 import *

# ------------------------------------------------------------

# logical qubit lq on physical qubit pq at depth d


def loc_name(lq, pq, d): return f"loc_l{lq}_p{pq}_d{d}"

# swap physical qubits pu and pv at depth d


def swap_name(pu, pv, d): return f"swap_{pu}_{pv}_d{d}"

# exactly one of the Boolean variables in `bs` is True


def exactly_one(bs): return PbEq([(b, 1) for b in bs], 1)


def solve_qubit_routing(coupling_edges,
                        initial_mapping,          # {logical → physical}
                        target_mapping,           # {logical → physical}
                        max_depth=10,
                        verbose=False):

    phys_qubits = sorted({q for e in coupling_edges for q in e})
    logical_qubits = sorted(set(initial_mapping.keys()))
    n_phys = len(phys_qubits)

    # make edges (u,v) with u < v
    E = [(min(u, v), max(u, v)) for u, v in coupling_edges]

    # for each depth we try to generate a solution
    for depth in range(10, max_depth + 1):
        if verbose:
            print(f"--- Trying depth = {depth} ---")

        s = Optimize()

        # Bool vars --------------------------------------------------
        Loc = {(lq, pq, d): Bool(loc_name(lq, pq, d))
               for lq in logical_qubits
               for pq in phys_qubits
               for d in range(depth + 1)}

        Swap = {(pu, pv, d): Bool(swap_name(pu, pv, d))
                for (pu, pv) in E
                for d in range(depth)}

        # (1) initial placement -------------------------------------
        for lq, pq in initial_mapping.items():
            for p in phys_qubits:
                s.add(Loc[(lq, p, 0)] == (p == pq))

        # (2) target placement --------------------------------------
        for lq, pq in target_mapping.items():
            for p in phys_qubits:
                s.add(Loc[(lq, p, depth)] == (p == pq))

        # (3) exclusivity constraints -------------------------------
        for d in range(depth + 1):
            # each logical is on exactly one physical
            for lq in logical_qubits:
                s.add(exactly_one([Loc[(lq, p, d)] for p in phys_qubits]))
            # each physical hosts exactly one logical
            for pq in phys_qubits:
                s.add(exactly_one([Loc[(lq, pq, d)] for lq in logical_qubits]))

        # (4) transition after applying SWAPs ---------------------------------
        for d in range(depth):
            # 4a) swap qubits after applying a swap
            for (pu, pv) in E:
                sw = Swap[(pu, pv, d)]
                for lq in logical_qubits:
                    s.add(Implies(sw, Loc[(lq, pu, d+1)] == Loc[(lq, pv, d)]))
                    s.add(Implies(sw, Loc[(lq, pv, d+1)] == Loc[(lq, pu, d)]))

            # 4b) qubits don't change position if we don't apply a swap that touches them
            for lq in logical_qubits:
                for pq in phys_qubits:
                    none = And(*[Not(Swap[(u, v, d)])
                                 for (u, v) in E if pq in (u, v)])
                    s.add(
                        Implies(none, Loc[(lq, pq, d+1)] == Loc[(lq, pq, d)]))

            # 4c) no overlapping swaps in the same depth
            for pq in phys_qubits:
                incident = [Swap[(u, v, d)] for (u, v) in E if pq in (u, v)]
                s.add(AtMost(*incident, 1))

        print("HERE")
        total = Int('total_swaps')
        s.add(total == Sum([If(sw, 1, 0) for sw in Swap.values()]))
        print("BEFORE minimize")
        s.minimize(total)

        if s.check() == sat:
            min_swaps = s.model()[total].as_long()
            if verbose:
                print(f"depth {depth}: optimum = {min_swaps} swaps")

                # ========== 2)  enumerate *all* optimal schedules ==========
            s2 = Solver()
            s2.add(s.assertions())     # reuse every constraint
            s2.add(total == min_swaps)   # …plus the optimum requirement

            # (5) SAT check ---------------------------------------------
            if s2.check() == sat:
                m = s2.model()
                schedule = []
                for d in range(depth):
                    layer = [(u, v) for (u, v) in E
                             if m.evaluate(Swap[(u, v, d)], model_completion=True)]
                    if layer:
                        schedule.append(layer)
                return schedule       # minimal depth found

    return None                   # no route within max_depth


# ------------------------------------------------------------------
#  Post-execution checker
# ------------------------------------------------------------------
def verify_schedule(coupling_edges,
                    init_map_log2phys,
                    goal_map_log2phys,
                    schedule_layers,                 # list[list[(u,v)]]
                    verbose=False):
    """
    Return True iff  applying `schedule_layers` starting from `init_map`
    reaches exactly `goal_map` and every layer is legal.

    Layers: schedule_layers[depth]  == list of edges swapped *in parallel*
    """

    # ---------- canonical data -------------------------------------
    Eset = {tuple(sorted(e)) for e in coupling_edges}

    #  Convert to phys→logical for easier mutation
    phys2log = {pq: None for pq in {q for e in coupling_edges for q in e}}
    for lq, pq in init_map_log2phys.items():
        phys2log[pq] = lq

    # ---------- simulate layer by layer ----------------------------
    for depth, layer in enumerate(schedule_layers):
        if verbose:
            print(f"Executing layer {depth}: {layer}")

        # a) legality checks
        seen = set()
        for u, v in layer:
            edge = tuple(sorted((u, v)))
            if edge not in Eset:
                if verbose:
                    print(f"Illegal edge {edge} not in coupling map")
                return False
            if u in seen or v in seen:
                if verbose:
                    print("Vertex-disjointness violated in this layer")
                return False
            seen.update((u, v))

        # b) perform swaps
        for u, v in layer:
            phys2log[u], phys2log[v] = phys2log[v], phys2log[u]

    # ---------- compare with goal mapping --------------------------
    for lq, pq_goal in goal_map_log2phys.items():
        if phys2log[pq_goal] != lq:
            if verbose:
                print("Final placement mismatch: "
                      f"logical {lq} expected on phys {pq_goal}, "
                      f"but found {phys2log[pq_goal]}")
            return False

    # also ensure no stray logical sits on a physical qubit that goal
    # says should be empty (covers idle logicals if any)
    for pq, lq in phys2log.items():
        if lq is not None and goal_map_log2phys.get(lq, pq) != pq:
            if verbose:
                print(f"Logical {lq} ended on phys {pq}, "
                      "which is not its goal location.")
            return False

    return True


"""
0-1-2-3-4
1-0-2-4-3
1-2-0-4-3
1-2-4-0-3
1-4-2-3-0
4-1-2-3-0
"""

# coupling map
E = [
    (1, 0), (1, 2), (3, 2), (4, 3), (4, 15), (5, 4), (6, 5), (7, 6), (7, 8), (8, 9),
    (10, 9), (10, 11), (11, 12), (12, 13), (14,
                                            0), (14, 18), (16, 8), (17, 12), (17, 30),
    (18, 19), (19, 20), (20, 33), (21, 20), (21, 22), (22, 15), (23, 22), (23, 24),
    (25, 24), (26, 16), (26, 25), (26, 27), (28, 27), (29, 28), (29, 30), (31, 30),
    (31, 32), (32, 36), (33, 39), (34, 24), (35, 28), (35, 47), (36, 51), (37, 38),
    (38, 39), (40, 39), (41, 40), (41, 53), (42, 41), (43, 34), (43, 42), (43, 44),
    (45, 44), (45, 46), (47, 46), (47, 48), (49, 48), (49, 50), (50, 51), (52, 37),
    (53, 60), (54, 45), (55, 49), (56, 52), (56, 57), (57, 58), (59, 58), (59, 60),
    (61, 60), (61, 62), (63, 62), (63, 64), (64, 54), (64, 65), (66, 65), (67, 66),
    (68, 55), (68, 67), (69, 68), (69, 70), (71, 58), (71, 77), (72, 62), (73, 66),
    (73, 85), (74, 70), (75, 76), (77, 76), (78, 77), (78, 79), (79, 91), (80, 79),
    (80, 81), (81, 72), (81, 82), (82, 83), (83, 84), (85, 84), (86, 85), (86, 87),
    (87, 88), (89, 74), (89, 88), (90, 75), (90, 94), (92, 83), (92, 102), (93, 87),
    (93, 106), (95, 94), (95, 96), (97, 96), (97, 98), (98, 91), (99, 98), (99, 100),
    (101, 100), (101, 102), (102, 103), (104,
                                         103), (105, 104), (106, 105), (107, 106),
    (107, 108), (109, 96), (110, 100), (110,
                                        118), (111, 104), (112, 108), (112, 126),
    (113, 114), (114, 109), (114, 115), (116,
                                         115), (117, 116), (117, 118), (119, 118),
    (119, 120), (120, 121), (121, 122), (122,
                                         111), (123, 122), (124, 123), (125, 124),
    (126, 125)
]

# E = [(min(u, v), max(u, v)) for (u, v) in E]

# logical → physical


init = {i: i for i in range(127)}  # identity mapping
goal = init.copy()

goal[0] = 4
goal[4] = 0


schedule = solve_qubit_routing(E, init, goal, max_depth=10, verbose=True)

if schedule is None:
    print("No solution up to depth 10.")
else:
    print(f"\nFound {len(schedule)} solutions:")
    for d, swaps in enumerate(schedule):
        print(f"  depth {d}: {swaps}")

    ok = verify_schedule(E, init, goal, schedule, verbose=True)
    print("\nSchedule is", "VALID ✅" if ok else "INVALID ❌")
