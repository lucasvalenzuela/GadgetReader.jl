# Setup of the doctests, included by docs/make.jl and by the doctests in CI, so that both run with the same setup.
using Documenter: DocMeta
using GadgetReader

# The mock output of a Gadget simulation of the tests, written once for all doctests.
module GadgetReaderDocs
using GadgetReader
include(joinpath(@__DIR__, "..", "test", "mockdata.jl"))
const MOCK = write_mockdata(mktempdir())
end

DocMeta.setdocmeta!(
    GadgetReader,
    :DocTestSetup,
    quote
        using GadgetReader
        using Main.GadgetReaderDocs: MOCK, mock_simulation
        sim = mock_simulation(MOCK.dir)
    end;
    recursive=true,
)
