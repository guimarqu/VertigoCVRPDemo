# Vertigo CVRP demo

## The problem

Identical vehicles start from a depot. Each one serves a few customers, then returns to the
depot. Each customer has a demand and must be visited exactly once. The load of a vehicle cannot
exceed its capacity. The goal is to minimize the total distance.

Let vertex 1 be the depot, `C` the customers, `A` the arcs, `c_ij` the distances, `d_i` the
demands, `Q` the capacity and `K` the vehicles. `x_kij` is 1 when vehicle `k` goes from `i` to
`j`, and `y_k` is 1 when vehicle `k` is used. `u_i` is the load of the vehicle when it leaves `i`, if it
picks up the demands: it grows along a route, which excludes the cycles away from the depot. `K_min` is
the smallest number of routes allowed:

```math
\begin{aligned}
\min \ & \sum_{k \in K} \sum_{(i,j) \in A} c_{ij} x_{kij} \\
& \sum_{k \in K} \sum_{i : (i,j) \in A} x_{kij} = 1 && j \in C && \text{(cover)} \\
& \sum_{i : (i,j) \in A} x_{kij} = \sum_{i : (j,i) \in A} x_{kji} && k \in K,\ j \in C && \text{(flow)} \\
& \sum_{j : (1,j) \in A} x_{k1j} = y_k && k \in K && \text{(depart)} \\
& \sum_{(i,j) \in A} d_j x_{kij} \le Q\, y_k && k \in K && \text{(capacity)} \\
& u_j \ge u_i + d_j - Q \Big(1 - \sum_{k \in K} x_{kij}\Big) && (i,j) \in A,\ i, j \in C && \text{(growth)} \\
& \sum_{k \in K} y_k \ge K_{\min} &&&& \text{(fleet)} \\
& x, y \in \{0, 1\},\ d_i \le u_i \le Q
\end{aligned}
```

## Instances and BKS

- **Instances**: the sets A, B, E, F, M, P and X of [CVRPLIB](https://galgos.inf.puc-rio.br/cvrplib/), 195
  instances. They are downloaded, not copied here, except A-n32-k5. Distances are rounded to the nearest integer.
- **BKS**: the instance tables and solution files of CVRPLIB.

The values are in [`benchmark/bks.csv`](benchmark/bks.csv), each with its source.
