"""Finite check of the successor argument in Section 5. No ODE simulation."""

from itertools import product


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def successors(opened, loop_inside, heart_at_b, heart_at_c):
    """Inputs say whether the chosen side continues around each circuit."""
    x, y = opened
    edges = ("AA", y+x, "BC", "CB", "E"+y, x+"I")
    rule = {}
    for vertex, incoming, outgoing, continues in (
        ("A", "AA", "AA", loop_inside),
        ("B", "CB", "BC", heart_at_b),
        ("C", "BC", "CB", heart_at_c),
    ):
        ins = [edge for edge in edges if edge[1] == vertex]
        outs = [edge for edge in edges if edge[0] == vertex]
        degree = 1 if vertex == "C" else 2
        require(len(ins) == len(outs) == degree, "unexpected local degree")
        ins.remove(incoming)
        outs.remove(outgoing)
        # At C the alternative outgoing branch does not belong to the graph.
        other = outs[0] if outs else None
        rule[incoming] = outgoing if continues else other
        if ins:
            rule[ins[0]] = other if continues else outgoing
    rule[x+"I"] = None  # Both exits at I are unassigned.
    require(set(rule) == set(edges), "missing head")
    return rule


def walk(rule, start):
    route = []
    current = start
    while current is not None:
        if current in route:
            return route, set(route[route.index(current):])
        route.append(current)
        current = rule[current]
    return route, set()


def main():
    cases = routes = longest = controls = 0
    for opened, heart_b in product(("AB", "BA"), (False, True)):
        # Allow either global side of the heart. Only opposite local
        # continuation conditions at B and C are needed.
        rule = successors(opened, False, heart_b, not heart_b)
        cases += 1
        for start in rule:
            route, cycle = walk(rule, start)
            require(not cycle and len(route) <= 6, "nonterminating route")
            routes += 1
            longest = max(longest, len(route))
        wrong_loop = successors(opened, True, heart_b, not heart_b)
        require(walk(wrong_loop, "AA")[1] == {"AA"}, "loop control failed")
        controls += 1
    for opened in ("AB", "BA"):
        wrong_heart = successors(opened, False, True, True)
        require(walk(wrong_heart, "BC")[1] == {"BC", "CB"},
                "heart control failed")
        controls += 1
    print(f"Successor tables: {cases}")
    print(f"Terminating routes: {routes}")
    print(f"Maximum edge visits: {longest} (bound 6)")
    print(f"Negative controls with the predicted cycles: {controls}")
    print("PASS (finite successor rule only)")


if __name__ == "__main__":
    main()
