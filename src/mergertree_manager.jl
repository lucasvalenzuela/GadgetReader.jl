module DefaultMergerTreeManager

import ..GadgetReader
import ..GadgetReader: GadgetSimulation, MergerTreeManager
import ..GadgetReaderTrees: GadgetMergerTree
using GadgetTrees
using Memoize

function has_tree(sim::GadgetSimulation)
    any(isfile.(joinpath.(sim.dir, ["treedata", "treedata.orig"])))
end

@memoize function get_tree(sim::GadgetSimulation; verbose=false)
    dir = sim.dir
    if isdir(joinpath(dir, "treedata"))
        dir = joinpath(dir, "treedata")
    elseif isdir(joinpath(dir, "treedata.orig"))
        dir = joinpath(dir, "treedata.orig")
    else
        error("No tree available")
    end
    filename = readdir(dir; sort=false)[1]
    filenamebase = split(filename, ".")[1]
    gadget_tree = read_tree(joinpath(dir, filenamebase * ".0"); global_indices=false, verbose)
    return GadgetMergerTree(sim, gadget_tree)
end

mergertree_manager(props, units) = MergerTreeManager(has_tree, get_tree, props, units)

end # module
