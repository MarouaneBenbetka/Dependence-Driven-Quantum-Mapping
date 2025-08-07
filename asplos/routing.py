

class Qlosure():
    def __init__(self, edges, with_circuit=True) -> None:
        self.backend_connections = set(tuple(edge) for edge in edges)
        self.backend = build_backend_graph(edges)
