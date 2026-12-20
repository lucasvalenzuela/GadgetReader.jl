# The 0-based IDs of the first halo and subhalo in each subfind file of a snapshot, its first indices. Unless they are
# taken from the files written by `write_first_indices`, they are read from the headers of the files in the order of
# the files and only as far as they are needed. The first indices of the files `0:nknown-1` are known. `halos` and
# `subhalos` have one entry per file and are set before `nknown` becomes positive, and their entries are not changed
# once they are known, so that known entries are read without a lock. `lock` is held to read more headers.
mutable struct FirstIndices
    halos::Vector{Int}
    subhalos::Vector{Int}
    @atomic nknown::Int
    const lock::ReentrantLock
end

FirstIndices() = FirstIndices(Int[], Int[], 0, ReentrantLock())
FirstIndices(halos::Vector{Int}, subhalos::Vector{Int}) =
    FirstIndices(halos, subhalos, length(halos), ReentrantLock())

# A value that is computed by the first task that needs it, while the other tasks that need it wait for it. If the
# computation throws, the value stays unset and is computed again the next time it is needed.
mutable struct Once{T}
    @atomic isset::Bool
    const lock::ReentrantLock
    value::T
    Once{T}() where {T} = new{T}(false, ReentrantLock())
end

@inline function _get!(compute, o::Once)
    (@atomic :acquire o.isset) && return o.value
    return _set!(compute, o)
end

@noinline function _set!(compute, o::Once)
    return @lock o.lock begin
        if !(@atomic :monotonic o.isset)
            o.value = compute()
            @atomic :release o.isset = true
        end
        o.value
    end
end

# The values of keys, each computed once. The dictionary is not changed once it is stored: a new key is added to a
# copy, which then replaces the dictionary. A key is therefore looked up without a lock, and the lock is held only
# to add a key, not while its value is computed, so that the values of different keys are computed in parallel.
mutable struct CacheDict{K,V}
    @atomic entries::Dict{K,Once{V}}
    const lock::ReentrantLock
end

CacheDict{K,V}() where {K,V} = CacheDict{K,V}(Dict{K,Once{V}}(), ReentrantLock())

# The value of `key`, which `compute()` returns if it is not cached yet.
@inline function _cached!(compute, c::CacheDict, key)
    o = get(@atomic(:acquire, c.entries), key, nothing)
    isnothing(o) && (o = _add_entry!(c, key))
    return _get!(compute, o)
end

@noinline function _add_entry!(c::CacheDict{K,V}, key) where {K,V}
    return @lock c.lock begin
        entries = @atomic :acquire c.entries
        o = get(entries, key, nothing)
        if isnothing(o)
            o = Once{V}()
            newentries = copy(entries)
            newentries[key] = o
            @atomic :release c.entries = newentries
        end
        o
    end
end

# The value of `key` if it is cached, or else `nothing`.
function _cached_value(c::CacheDict, key)
    o = get(@atomic(:acquire, c.entries), key, nothing)
    isnothing(o) && return nothing
    (@atomic :acquire o.isset) || return nothing
    return o.value
end

Base.isempty(c::CacheDict) = isempty(@atomic :acquire c.entries)

Base.empty!(c::CacheDict{K,V}) where {K,V} = (@lock c.lock @atomic :release c.entries = Dict{K,Once{V}}(); c)


# The objects of a simulation that are read once and kept in memory: snapshots, headers, the info lines of the particle
# files of each snapshot (in Gadget format 1 the default ones, in format 2 those of the first file and of the first file
# with particles of each type), the info blocks and first indices of the subfind files, the files of first indices, unit
# conversion parameters, merger trees, and the files of the Poor Man's Tree. Several tasks can use the cache at the same
# time: each object is read by the first task that needs it, and objects of different keys are read in parallel.
#
# Each `GadgetReaderConfig` creates its own cache, which belongs to the first simulation directory that uses it: `dir`
# is that directory, and `bindlock` is held while a simulation binds the cache and sets the row names of the block Zs,
# so that `dir` is not visible to other tasks before the names are set. `binding` is the task that holds
# the lock and the directory that it binds.
mutable struct GadgetCache
    @atomic dir::Union{Nothing,String}
    @atomic binding::Union{Nothing,Tuple{Task,String}}
    const bindlock::ReentrantLock
    const snapshots::CacheDict{Int,Any}
    const headers::CacheDict{String,SnapshotHeader}
    const infolines::CacheDict{Int,Vector{InfoLine}}
    const typeinfolines::CacheDict{Tuple{Int,Int},Vector{InfoLine}}
    const firstheader::CacheDict{Nothing,SnapshotHeader}
    const subfindheaders::CacheDict{Int,SubfindHeader}
    const subfindinfos::CacheDict{Int,Vector{InfoLine}}
    const firstindexfiles::CacheDict{Symbol,Union{Nothing,Matrix{Int32}}}
    const firstindices::CacheDict{Int,FirstIndices}
    const snapparams::CacheDict{Int,CosmoReaderBase.SnapParams{Float64,Float64}}
    const trees::CacheDict{Tuple{Symbol,Any},Any}
    const poormanstreefiles::CacheDict{String,Vector{Int32}}
end

GadgetCache() = GadgetCache(
    nothing,
    nothing,
    ReentrantLock(),
    CacheDict{Int,Any}(),
    CacheDict{String,SnapshotHeader}(),
    CacheDict{Int,Vector{InfoLine}}(),
    CacheDict{Tuple{Int,Int},Vector{InfoLine}}(),
    CacheDict{Nothing,SnapshotHeader}(),
    CacheDict{Int,SubfindHeader}(),
    CacheDict{Int,Vector{InfoLine}}(),
    CacheDict{Symbol,Union{Nothing,Matrix{Int32}}}(),
    CacheDict{Int,FirstIndices}(),
    CacheDict{Int,CosmoReaderBase.SnapParams{Float64,Float64}}(),
    CacheDict{Tuple{Symbol,Any},Any}(),
    CacheDict{String,Vector{Int32}}(),
)

Base.show(io::IO, ::GadgetCache) = print(io, "GadgetCache()")

function _clear!(cache::GadgetCache)
    for name in fieldnames(GadgetCache)
        c = getfield(cache, name)
        c isa CacheDict && empty!(c)
    end
    return cache
end
