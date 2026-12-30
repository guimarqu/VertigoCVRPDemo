# Workaround for wrong bounds of Vertigo after a time limit, see ISSUES_DRAFT.md (draft 3).
#
# When the time runs out inside a column generation run, Vertigo can call the node infeasible, or
# its LP optimal with a wrong value. The bound of the whole search, and even `OPTIMAL`, are then
# wrong. `solve_cvrp` avoids it in two steps:
# - `CompleteRuns` lifts the limit inside column generation once the root is done. The search still
#   stops between two nodes, so it ends late by one node and its strong branching probes;
# - `proved_output` drops the bound if the time ran out before that, at the root.

"""
    CompleteRuns(rule) <: AbstractBranchingStrategy

Branch as `rule` does, and let every column generation run after the root go to its end.
"""
mutable struct CompleteRuns{R} <: Vertigo.Branching.AbstractBranchingStrategy
    rule::R
    root_done::Bool    # the root was branched before the time ran out
end
CompleteRuns(rule) = CompleteRuns(rule, false)

function Vertigo.Branching.select_branching_variable(
    strategy::CompleteRuns, workspace, node, primal_values::Dict{MOI.VariableIndex,Float64}
)
    if time() < workspace.deadline
        strategy.root_done = true
    end
    Vertigo.ColGen.set_deadline!(workspace.ws, Inf)
    return Vertigo.Branching.select_branching_variable(strategy.rule, workspace, node, primal_values)
end

function Vertigo.Branching.on_node_evaluated(strategy::CompleteRuns, workspace, node, cg_output)
    return Vertigo.Branching.on_node_evaluated(strategy.rule, workspace, node, cg_output)
end

# `output` of a search that has just ended, without its bound if the time ran out at the root.
# The incumbent stays: `check_solution` does not depend on the bound.
function proved_output(output, strategy::CompleteRuns, workspace)
    if strategy.root_done || time() < workspace.deadline
        return output
    end
    return BPOutput(Vertigo.TIME_LIMIT, output.incumbent, -Inf, output.nodes_explored, nothing,
        output.cut_statistics)
end
