# Creating a simulation infers the constructors of the config, whose default property configs are large, which takes
# seconds. The workload compiles them for each kind of simulation, with and without an auxiliary directory.
@setup_workload begin
    dir = mktempdir()
    @compile_workload begin
        for kind in (:cosmological, :zoom, :isolated)
            GadgetSimulation(dir; name="Precompile", kind)
            GadgetSimulation(dir; name="Precompile", kind, auxdir=dir)
        end
    end
    rm(dir; recursive=true)
end
