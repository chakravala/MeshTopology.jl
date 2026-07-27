module MeshTopology

#   This file is part of MeshTopology.jl
#   It is licensed under the GPL license
#   MeshTopology Copyright (C) 2023 Michael Reed
#       _           _                         _
#      | |         | |                       | |
#   ___| |__   __ _| | ___ __ __ ___   ____ _| | __ _
#  / __| '_ \ / _` | |/ / '__/ _` \ \ / / _` | |/ _` |
# | (__| | | | (_| |   <| | | (_| |\ V / (_| | | (_| |
#  \___|_| |_|\__,_|_|\_\_|  \__,_| \_/ \__,_|_|\__,_|
#
#   https://github.com/chakravala
#   https://crucialflow.com
#                   _    _____                  _
#   /\/\   ___  ___| |__/__   \___  _ __   ___ | | ___   __ _ _   _
#  /    \ / _ \/ __| '_ \ / /\/ _ \| '_ \ / _ \| |/ _ \ / _` | | | |
# / /\/\ \  __/\__ \ | | / / | (_) | |_) | (_) | | (_) | (_| | |_| |
# \/    \/\___||___/_| |_\/   \___/| .__/ \___/|_|\___/ \__, |\__, |
#                                  |_|                  |___/ |___/

using StaticVectors, SparseArrays, LinearAlgebra, Base.Threads
import Base: @pure, OneTo, getindex
import LinearAlgebra: cross
import AbstractTensors
import AbstractTensors: value
import StaticVectors: countvalues

export Values, resample

"""
    resample(m,i...)

Resamples a ranged `ProductSpace` or related objects.
"""
resample(m::OneTo,i::Int) = LinRange(1,m.stop,i)
resample(m::UnitRange,i::Int) = LinRange(m.start,m.stop,i)
resample(m::StepRange,i::Int) = LinRange(m.start,m.stop,i)
resample(m::LinRange,i::Int) = LinRange(m.start,m.stop,i)
resample(m::StepRangeLen,i::Int) = Base.range_start_step_length(m[1],(step(m)*(m.len-1))/(i-1),i)
resample(m::AbstractRange) = m
resample(m::AbstractRange,i::NTuple{1,Int}) = resample(m,i...)
resample(m::AbstractArray{T,0},::Tuple{}=size(m)) where T = m
#resample(m::ProductSpace,i::NTuple=size(m)) = ProductSpace(resample.(split(m),i))
resample(m::AbstractVector,i::NTuple{1,Int}) = resample(m,i...)
resample(m::AbstractVector,i::Int=length(m)) = LinRange(m[1],m[end],i)

export CrossRange
struct CrossRange <: AbstractVector{Int}
    n::Int
    m::Int
    CrossRange(n::Int) = new(n,crossrange(n))
end

crossrange(n) = Int((isodd(n) ? n+1 : n)/2)-1

Base.iterate(t::CrossRange) = (getindex(t,1),1)
Base.iterate(t::CrossRange,state) = (s=state+1; s≤length(t) ? (getindex(t,s),s) : nothing)

#Base.resize!(m::CrossRange,i) = (m.n = i; m.m = crossrange(n))
Base.size(m::CrossRange) = (length(m),)
Base.length(m::CrossRange) = m.n
Base.getindex(m::CrossRange,i::Int) = i≤m.m ? i+m.m : i-m.m

# ImmersedTopology

export ImmersedTopology, ProductTopology, SimplexTopology, SimplexManifold
export QuotientTopology, OpenTopology, CompactTopology
export topology, immersion, vertices, iscover

"""
    ImmersedTopology{N,M} = AbstractArray{Values{N,Int},M}

Any `ImmersedTopology{N,M}` is also an `M`-dimensional `AbstractArray` of `Values{N,Int}`.
"""
const ImmersedTopology{N,M} = AbstractArray{Values{N,Int},M}

"""
    immersion(m) -> ImmersedTopology

Returns the associated `ImmersedTopology` of any `FrameBundle` or related object.
"""
const immersion = ImmersedTopology

"""
    sdims(::ImmersedTopology{N}) where N = N

Dimension `N` of the associated immersed simplex.
"""
sdims(m::ImmersedTopology{N}) where N = N
sdims(m::Type{<:ImmersedTopology{N}}) where N = N

"""
    immersiontype(m) -> DataType

Returns the `typeof` the `immersion` of `m`.
"""
immersiontype(m::ImmersedTopology) = typeof(m)


"""
    fullimmersion(m) -> ImmersedTopology

Returns full associated `ImmersedTopology` of subspace `FrameBundle` or related object.
"""
fullimmersion(m::ImmersedTopology) = m

topology(m::ImmersedTopology{N,1}) where N = m
subelements(m::ImmersedTopology{N,1}) where N = OneTo(length(m))

@pure Base.eltype(::Type{ImmersedTopology{N}}) where N = Values{N,Int}

# ProductTopology

"""
    ProductTopology{N} <: ImmersedTopology{N,N}

Define basic `ProductTopology` by ranges of integers,
```julia
julia> ProductTopology(11,11)
11×11 ProductTopology{2, OneTo{Int64}}:
...

julia> ProductTopology(1:11,1:11)
11×11 ProductTopology{2, UnitRange{Int64}}:
...
```
"""
struct ProductTopology{N,S<:AbstractVector{Int}} <: ImmersedTopology{N,N}
    v::Values{N,S}
    ProductTopology(v::Values{N,S}) where {N,S<:AbstractVector{Int}} = new{N,S}(v)
end
ProductTopology() = ProductTopology(Values{0,Vector{Int}}())
ProductTopology(i::Int,jk::Int...) = ProductTopology(Values(OneTo(i),OneTo.(jk)...))
ProductTopology(i::Int) = ProductTopology(Values((OneTo(i),)))
ProductTopology(i::AbstractVector) = ProductTopology(Values((i,)))
ProductTopology(i::AbstractVector,jk::AbstractVector...) = ProductTopology(Values(i,jk...))

Base.show(io::IO,t::ProductTopology{N,<:AbstractRange} where N) = print(io,Values(getindex.(t.v,1)),':',Values(getindex.(t.v,length.(t.v))))

(::Base.Colon)(min::Values{N,Int},max::Values{N,Int}) where N = ProductTopology(Colon().(value(min),value(max)))
(::Base.Colon)(min::Values{N,Int},step::Values{N,Int},max::Values{N,Int}) where N = ProductTopology(Colon().(value(min),value(step),value(max)))

Base.iterate(t::ProductTopology) = (getindex(t,1),1)
Base.iterate(t::ProductTopology,state) = (s=state+1; s≤length(t) ? (getindex(t,s),s) : nothing)

resize(::OneTo,i) = OneTo(i)
resize(m::StepRange,i) = isone(m.start) ? (1:1:i) : (i:-1:1)
resize(m::CrossRange,i) = CrossRange(i)
resize(m::ProductTopology{1},i) = ProductTopology(@inbounds resize(m.v[1],i))
@generated function resize(m::ProductTopology{N},i) where N
    Expr(:call,:ProductTopology,Expr(:call,:Values,[j≠N ? :(@inbounds m.v[$j]) : :(@inbounds resize(m.v[$j],i)) for j ∈ countvalues(1,N)]...))
end

resample(m,i::Int...) = resample(m,i)
resample(m::ProductTopology{1},i::NTuple{1}=size(m)) = ProductTopology(@inbounds resize(m.v[1],i[1]))
@generated function resample(m::ProductTopology{N},i::NTuple{N}=size(m)) where N
    Expr(:call,:ProductTopology,Expr(:call,:Values,[:(@inbounds resize(m.v[$j],i[$j])) for j ∈ countvalues(1,N)]...))
end

@generated Base.size(m::ProductTopology{N}) where N = :(($([:(size(@inbounds m.v[$i])...) for i ∈ 1:N]...),))
@generated Base.getindex(m::ProductTopology{N},i::Vararg{Int}) where N = :(Values{N,Int}($([:((@inbounds m.v[$j])[@inbounds i[$j]]) for j ∈ 1:N]...)))
Base.getindex(m::ProductTopology{1},i::Int) = Values(((@inbounds m.v[1])[i],))
@pure Base.getindex(t::ProductTopology,i::CartesianIndex) = getindex(t,i.I...)
@pure Base.eltype(::Type{<:ProductTopology{N}}) where N = Values{N,Int}

Base.IndexStyle(::ProductTopology) = IndexCartesian()
function Base.getindex(A::ProductTopology, I::Int)
    Base.@_inline_meta
    @inbounds getindex(A, Base._to_subscript_indices(A, I)...)
end
function Base._to_subscript_indices(A::ProductTopology, i::Int)
    Base.@_inline_meta
    Base._unsafe_ind2sub(A, i)
end
function Base._ind2sub(A::ProductTopology, ind)
    Base.@_inline_meta
    Base._ind2sub(axes(A), ind)
end

#exclude(m::ProductTopology{N},n::Int) where N = ProductTopology(m.v[vcat([i≠n ? Values((i,)) : Values{0,Int}() for i ∈ countvalues(1,N)]...)])
#exclude(m::ProductTopology{N},n::Int...) where N = ProductTopology(m.v[vcat([i∉n ? Values((i,)) : Values{0,Int}() for i ∈ countvalues(1,N)]...)])
@inline exclude(m::ProductTopology) = m
@inline exclude(m::ProductTopology{2},::Val{1}) = ProductTopology(m.v[2])
@inline exclude(m::ProductTopology{2},::Val{2}) = ProductTopology(m.v[1])
@generated function exclude(m::ProductTopology{N},::Val{n}) where {N,n}
    N==2 && (return :(ProductTopology(m.v[$n])))
    vals = vcat([i≠n ? Values((i,)) : Values{0,Int}() for i ∈ countvalues(1,N)]...)
    :(ProductTopology(m.v[$vals]))
end
@generated function exclude(m::ProductTopology{N},::Val{n1},::Val{n2}) where {N,n1,n2}
    vals = vcat([i∉(n1,n2) ? Values((i,)) : Values{0,Int}() for i ∈ countvalues(1,N)]...)
    :(ProductTopology(m.v[$vals]))
end
@generated function exclude(m::ProductTopology{N},::Val{n1},::Val{n2},::Val{n3}) where {N,n1,n2,n3}
    vals = vcat([i∉(n1,n2,n3) ? Values((i,)) : Values{0,Int}() for i ∈ countvalues(1,N)]...)
    :(ProductTopology(m.v[$vals]))
end
@generated function exclude(m::ProductTopology{N},::Val{n1},::Val{n2},::Val{n3},::Val{n4}) where {N,n1,n2,n3,n4}
    vals = vcat([i∉(n1,n2,n3,n4) ? Values((i,)) : Values{0,Int}() for i ∈ countvalues(1,N)]...)
    :(ProductTopology(m.v[$vals]))
end

cross(a::ProductTopology,b::ProductTopology) = ProductTopology(Values(a.v...,b.v...))
cross(a::ProductTopology,b::AbstractVector{Int}) = ProductTopology(Values(a.v...,b))
cross(a::AbstractVector{Int},b::ProductTopology) = ProductTopology(Values(a,b.v...))
cross(a::ProductTopology,b::Int) = a × OneTo(b)
cross(a::Int,b::ProductTopology) = OneTo(a) × b

# SimplexTopology

top_id = 0

refval(p) = p
refval(p::Base.RefValue) = p.x
refnodes(p::Int) = Ref(p)
refnodes(p::Base.RefValue) = p
const RefInt = Union{Base.RefValue{Int},Int}

"""
    SimplexTopology{N} <: ImmersedTopology{N,1}

Defines continuous subspaces of a `fulltopology` over `N`-dimensional `Simplex` spaces having `vertices` and  `subelements` defined and indexed in its simplicial complex.
```Julia
bundle(t) # cache identification
fulltopology(t) # full element list
vertices(t) # # subspace vertices
totalnodes(t) # full node count
subelements(t) # list of elements
fullvertices(t) # fulltopology vertices
verticesinv(t) # inverted data of vertices
```
Related methods include `bundle`, `fulltopology`, `topology`, `fullvertices`, `vertices`, `totalelements`, `elements`, `subelements`, `totalnodes`, `nodes`, `istotal`, `isfull`, `iscover`, `fullimmersion`, `subimmersion`.
"""
struct SimplexTopology{N,P<:AbstractVector{Int},F<:AbstractVector{Int},T} <: ImmersedTopology{N,1}
    id::Int # bundle
    t::Vector{Values{N,Int}} # fulltopology
    i::P # vertices
    p::Base.RefValue{Int} # totalnodes
    f::F # subelements
    I::P # fullvertices
    v::P # verticesinv
    function SimplexTopology(id::Int,t::Vector{Values{N,Int}},i::P,p::RefInt,f::F=OneTo(length(t)),I::P=i,ist::Bool=length(i)==refval(p),isf::Bool=length(f)==length(t)) where {N,P,F}
        new{N,P,F,(ist,isf)}(id,t,i,refnodes(p),f,I,verticesinv(p,i,ist && isf))
    end
    function SimplexTopology(id::Int,t::Vector{Values{N,Int}},i::P,p::RefInt,f::F,I::OneTo,ist::Bool=length(i)==refval(p),isf::Bool=length(f)==length(t)) where {N,P<:DenseVector,F}
        new{N,P,F,(ist,isf)}(id,t,i,refnodes(p),f,collect(I),verticesinv(p,i,ist && isf))
    end
end

function SimplexTopology(id::Int,t::Vector,i=vertices(t),p::RefInt=maximum(i))
    ist = length(i)==refval(p)
    SimplexTopology(id,t,i,p,subelements(t),i,ist,true)
end
SimplexTopology(id::Int,t::Vector,p::RefInt) = SimplexTopology(id,t,vertices(t),p)
SimplexTopology(t::Vector,i=vertices(t),p::RefInt=maximum(i)) = SimplexTopology((global top_id+=1),t,i,p)
SimplexTopology(t::Vector,p::RefInt) = SimplexTopology(t,vertices(t),p)
SimplexTopology(t::SimplexTopology) = t

"""
    bundle(m::ImmersedTopology) -> Int

Returns integer identification of `bundle` cache.
"""
bundle(m::SimplexTopology) = m.id

"""
    fulltopology(m) -> Vector{Values{N,Int}}

Returns the `fulltopology` regardless of whether the `ImmersedTopology` subset `isfull`.
"""
fulltopology(m::SimplexTopology) = m.t

"""
    topology(m) -> AbstractVector{Values{N,Int}}

Returns a `view` into the `fulltopology` based on `subelements(m)` structure.
"""
topology(m::SimplexTopology) = isfull(m) ? fulltopology(m) : view(fulltopology(m),subelements(m))

"""
    totalelements(m) -> Int

Return the total number of elements in the `fulltopology(m)`.
"""
totalelements(m::SimplexTopology) = length(fulltopology(m))

"""
    elements(m) -> Int

Return the number of `subelements(m)`.
"""
elements(m::SimplexTopology) = length(subelements(m))

"""
    subelements(m) -> AbstractVector{Int}

Return the subspace element indices associated to `fulltopology(m)`.
"""
subelements(m::SimplexTopology) = m.f

"""
    refnodes(m) -> Base.RefValaue{Int}

Return the shared mutable `Base.RefValue{Int}` which counts `nodes(m)`.
"""
refnodes(m::SimplexTopology) = m.p
totalnodes!(m::SimplexTopology,p) = (refnodes(m).x = p)

"""
    totalnodes(m) -> Int

Return the number which counts the total number of `nodes` regardless of subspace.
"""
totalnodes(m::SimplexTopology) = refval(refnodes(m))

"""
    nodes(m) -> Int

Return the number of `vertices(m)` associated to the subspace `immersion(m)`.
"""
nodes(m::SimplexTopology) = length(vertices(m))

"""
    fullvertices(m) -> AbstractVector{Int}

Return the list of `vertices(m)` associated to the `fullimmersion(m)`.
"""
fullvertices(m::SimplexTopology) = m.I

"""
    vertices(m) -> AbstractVector{Int}

Return the list of `vertices(m)` associated to the subspace `immersion(m)`.
"""
vertices(m::SimplexTopology) = m.i
verticesinv(m::SimplexTopology) = m.v

Base.size(m::SimplexTopology) = size(subelements(m))
Base.length(m::SimplexTopology) = elements(m)
Base.axes(m::SimplexTopology) = axes(subelements(m))
Base.getindex(m::SimplexTopology,i::Int) = getindex(fulltopology(m),getfacet(m,i))
AbstractTensors.mdims(m::SimplexTopology{N}) where N = N

"""
    getimage(m,i) -> Int

Return the index of vertex subspace `immersion` in reference to the `fullimmersion`.
"""
getimage(m::SimplexTopology{N,<:AbstractVector} where N,i) = iscover(m) ? i : vertices(m)[i]
getimage(m::SimplexTopology{N,<:OneTo} where N,i) = i

"""
    getfacet(m,i) -> Int

Return the index of `subelements` in reference to the `fullimmersion`.
"""
getfacet(m::SimplexTopology{N,P,<:AbstractVector} where {N,P},i) = isfull(m) ? i : subelements(m)[i]
getfacet(m::SimplexTopology{N,P,<:OneTo} where{N,P},i) = i

"""
    istotal(m::SimplexTopology) -> Bool

Return `true` if `fulltopology(m)` is covering `totalnodes(m)`, and `false` otherwise.
"""
istotal(m::SimplexTopology{N,P,F,T} where {N,P,F}) where T = T[1]

"""
    isfull(m::SimplexTopology) -> Bool

Return `true` if `m` is equal to `fulltopology(m)`, and `false` otherwise.
"""
isfull(m::SimplexTopology{N,P,F,T} where {N,P,F}) where T = T[2]

"""
    iscover(m::SimplexTopology) -> Bool

Return `true` if `isfull(m) && istotal(m)`, and `false` otherwise.
"""
iscover(m::SimplexTopology) = isfull(m) && istotal(m)

function untotal(t::SimplexTopology,p)
    SimplexTopology(bundle(t),topology(t),vertices(t),p,subelements(t),fullvertices(t),false,true)
end

function fullimmersion_vertices(m::ImmersedTopology)
    if istotal(m)
        OneTo(totalnodes(m))
    else
        out = fullvertices(m)
        n = length(out)
        maximum(out) == n ? OneTo(n) : out
    end
end

function fullimmersion(m::SimplexTopology)
    top,ind,ist = fulltopology(m),fullimmersion_vertices(m),istotal(m)
    SimplexTopology(bundle(m),top,ind,refnodes(m),OneTo(length(top)),ind,ist,true)
end

function Base.getindex(m::SimplexTopology,i::AbstractVector{Int})
    ind,top = getfacet(m,i),fulltopology(m)
    ver = vertices(view(top,ind))
    SimplexTopology(bundle(m),top,ver,refnodes(m),ind,vertices(m),istotal(m))
end

(m::SimplexTopology)(i::AbstractVector{Int}) = subtopology(m,i)
function subtopology(m::SimplexTopology{N},i::AbstractVector{Int}) where N
    top = fulltopology(m)
    ind = Vector{Int}()
    for j ∈ subelements(m)
        prod(top[j] .∈ Ref(i)) && push!(ind,j)
    end
    SimplexTopology(bundle(m),top,i,refnodes(m),ind,vertices(m),istotal(m))
end

getelement(m::SimplexTopology{N,<:OneTo} where N,i::Int) = m[i]
function getelement(m::SimplexTopology{N,<:AbstractVector} where N,i::Int)
    iscover(m) ? m[i] : getindex.(Ref(verticesinv(m)),m[i])
end

subtopology(m::SimplexTopology{N,<:OneTo} where N) = topology(m)
function subtopology(m::SimplexTopology{N,<:AbstractVector} where N)
    iscover(m) ? topology(m) : getelement.(Ref(m),OneTo(elements(m)))
end

"""
    subimmersion(m) -> ImmersedTopology

Return a modified `subimmersion` with all vertices re-indexed based on the subspace.
"""
function subimmersion(m::SimplexTopology{N,<:OneTo} where N)
    iscover(m) && (return m)
    top,ind = topology(m),vertices(m)
    SimplexTopology(0,top,ind,length(ind),OneTo(length(top)),ind,true,true)
end
function subimmersion(m::SimplexTopology{N,<:AbstractVector} where N)
    iscover(m) && (return m)
    top,p = topology(m),nodes(m)
    ver = OneTo(p)
    SimplexTopology(0,subtopology(m),ver,p,OneTo(length(top)),ver,true,true)
end

verticesinv(n,ind,isc) = isc ? ind : verticesinv(n,ind) # isc = iscover
verticesinv(n::Base.RefValue,ind) = verticesinv(refval(n),ind)
verticesinv(n::Int,ind::OneTo) = ind
function verticesinv(n::Int,ind)
    out = zeros(Int,n)
    out[ind] = OneTo(length(ind))
    return out
end

refine(m::SimplexTopology{N,<:AbstractVector,<:AbstractVector}) where N = m
function refine(m::SimplexTopology{N,<:OneTo,<:AbstractVector}) where N
    i = collect(vertices(m))
    fi = vertices(m)≠fullvertices(m) ? collect(fullvertices(m)) : i
    SimplexTopology(bundle(m),fulltopology(m),i,refnodes(m),subelements(m),fi,istotal(m),isfull(m))
end
function refine(m::SimplexTopology{N,<:AbstractVector,<:OneTo}) where N
    SimplexTopology(bundle(m),fulltopology(m),vertices(m),refnodes(m),collect(subelements(m)),fullvertices(m),istotal(m),isfull(m))
end
function refine(m::SimplexTopology{N,<:OneTo,<:OneTo}) where N
    i = collect(vertices(m))
    fi = vertices(m)≠fullvertices(m) ? collect(fullvertices(m)) : i
    SimplexTopology(bundle(m),fulltopology(m),i,refnodes(m),collect(subelements(m)),fi,istotal(m),isfull(m))
end

# DiscontinuousTopology

export DiscontinuousTopology, discontinuous, disconnect, continuous

"""
    DiscontinuousTopology{N} <: ImmersedTopology{N,1}

Defines discontinuous subspace of a `fulltopology` over `N`-dimensional `Simplex` spaces having `vertices` and  `subelements` defined and indexed in its simplicial complex.
```Julia
isdiscontinuous(t) # true if DiscontinuousTopology
isdisconnected(t) # true if graph of discontinuous
```
Calling `DiscontinuousToppology(::SimplexTopology)` initializes a discontinuous variant, while `SimplexTopology(::DiscontinuousTopology)` returns the initial continuous data.
Related methods include `bundle`, `fulltopology`, `topology`, `fullvertices`, `vertices`, `totalelements`, `elements`, `subelements`, `totalnodes`, `nodes`, `istotal`, `isfull`, `iscover`, `fullimmersion`, `subimmersion`, `isdiscontinuous`, `isdisconnected`, `continuous`, `discontinuous`, `disconnect`.
"""
struct DiscontinuousTopology{N,P<:AbstractVector{Int},T<:SimplexTopology{N}} <: ImmersedTopology{N,1}
    id::Int # bundle
    t::T
    i::P # vertices
    I::P # fullvertices
end

function DiscontinuousTopology(m::SimplexTopology)
    DiscontinuousTopology(iszero(bundle(m)) ? 0 : (global top_id+=1),m)
end
function DiscontinuousTopology(m::SimplexTopology,I)
    DiscontinuousTopology(iszero(bundle(m)) ? 0 : (global top_id+=1),m,I)
end
function DiscontinuousTopology(id::Int,m::SimplexTopology{N}) where N
    n = N*totalelements(m)
    I = zeros(Int,n)
    cols = columns(fulltopology(m))
    for j ∈ countvalues(1,N)
        I[j:N:n] = cols[j]
    end
    DiscontinuousTopology(id,m,I)
end
function DiscontinuousTopology(id::Int,m::SimplexTopology{N},I) where N
    i = if isfull(m)
        I
    else
        n = N*elements(m)
        i = zeros(Int,n)
        cols = columns(m)
        for j ∈ countvalues(1,N)
            i[j:N:n] = cols[j]
        end
    end
    DiscontinuousTopology(id,m,i,I)
end
SimplexTopology(m::DiscontinuousTopology) = m.t

function discontinuousvertices(m::DiscontinuousTopology{N}) where N
    n = totalnodes(m)
    I = zeros(Int,n)
    cols = OneTo(totalelements(m))
    for j ∈ countvalues(1,N)
        I[j:N:n] = cols
    end
    I
end

for fun ∈ (:totalelements,:elements,:subelements,:istotal,:isfull,:iscover)
    @eval $fun(m::DiscontinuousTopology) = $fun(SimplexTopology(m))
end
bundle(m::DiscontinuousTopology) = m.id
fulltopology(m::DiscontinuousTopology) = topology(fullimmersion(m))
topology(m::DiscontinuousTopology) = collect(m)
totalnodes(m::DiscontinuousTopology{N}) where N = N*totalelements(m)
nodes(m::DiscontinuousTopology{N}) where N = N*elements(m)
fullvertices(m::DiscontinuousTopology) = m.I
vertices(m::DiscontinuousTopology) = m.i

"""
    isdiscontinuous(m) -> Bool

Return `true` if `m` is a `DiscontinuousTopology`.
"""
isdiscontinuous(m::SimplexTopology) = false
isdiscontinuous(m::DiscontinuousTopology) = true

"""
    isdiscontinuous(m) -> Bool

Return `true` if `m` is a disconnected `DiscontinuousTopology`.
"""
isdisconnected(m::SimplexTopology) = false
isdisconnected(m::DiscontinuousTopology{N,<:OneTo} where N) = true
isdisconnected(m::DiscontinuousTopology{N,<:AbstractVector} where N) = false

Base.size(m::DiscontinuousTopology) = size(subelements(m))
Base.length(m::DiscontinuousTopology) = elements(m)
Base.axes(m::DiscontinuousTopology) = axes(subelements(m))
Base.getindex(m::DiscontinuousTopology{N},i::Int) where N = countvalues(1,N).+N*(getfacet(m,i)-1)
AbstractTensors.mdims(m::DiscontinuousTopology{N}) where N = N

getimage(m::DiscontinuousTopology{N,<:OneTo} where N,i) = i
getimage(m::DiscontinuousTopology{N,<:AbstractVector} where N,i) = vertices(m)[i]
getfacet(m::DiscontinuousTopology,i) = getfacet(SimplexTopology(m),i)

function fullimmersion(m::DiscontinuousTopology)
    ind = fullimmersion_vertices(m)
    DiscontinuousTopology(bundle(m),fullimmersion(SimplexTopology(m)),ind,ind)
end

function Base.getindex(m::DiscontinuousTopology,i::AbstractVector{Int})
    DiscontinuousTopology(bundle(m),SimplexTopology(m)[i],fullvertices(m))
end

(m::DiscontinuousTopology)(i::AbstractVector{Int}) = subtopology(m,i)
function subtopology(m::DiscontinuousTopology{N},i::AbstractVector{Int}) where N
    DiscontinuousTopology(bundle(m),subtopology(SimplexTopology(m),i),fullvertices(m))
end

"""
    continuous(m) -> ImmersedTopology

Return the original `continuous` data of possibly a `DiscontinuousTopology`.
"""
continuous(m::SimplexTopology) = m
continuous(m::DiscontinuousTopology) = SimplexTopology(m)

"""
    discontinuous(m) -> DiscontinuousTopology

Return a derived `DiscontinuousTopology` from a `SimplexTopology`.
"""
discontinuous(m::DiscontinuousTopology) = m
discontinuous(m::SimplexTopology) = DiscontinuousTopology(0,m)

"""
    disconnect(m) -> DiscontinuousTopology

Return a disconnected variant of a `DiscontinuousTopology`.
"""
disconnect(m::SimplexTopology) = disconnect(discontinuous(m))
disconnect(m::DiscontinuousTopology) = DiscontinuousTopology(bundle(m),SimplexTopology(m),OneTo(totalnodes(m)))

getelement(m::DiscontinuousTopology{N,P,<:SimplexTopology{N,<:OneTo}} where {N,P},i::Int) = m[i]
function getelement(m::DiscontinuousTopology{N,P,<:SimplexTopology{N,<:AbstractVector}} where {N,P},i::Int)
    iscover(m) ? m[i] : countvalues(1,N).+N*(i-1)
end

subtopology(m::DiscontinuousTopology{N,P,<:SimplexTopology{N,<:OneTo}} where {N,P}) = topology(m)
function subtopology(m::DiscontinuousTopology{N,P,<:SimplexTopology{N,<:AbstractVector}} where {N,P})
    iscover(m) ? topology(m) : getelement.(Ref(m),OneTo(elements(m)))
end

function subimmersion(m::DiscontinuousTopology)
    iscover(m) ? m : DiscontinuousTopology(subimmersion(SimplexTopology(m)))
end

function refine(m::DiscontinuousTopology{N,<:OneTo}) where N
    DiscontinuousTopology(bundle(m),refine(SimplexTopology(m)),collect(vertices(m)),collect(fullvertices(m)))
end
function refine(m::DiscontinuousTopology{N,<:AbstractVector}) where N
    DiscontinuousTopology(bundle(m),refine(SimplexTopology(m)),vertices(m),fullvertices(m))
end

#= VectorTopology

export VectorTopology

struct VectorTopology{N,T<:SimplexTopology{N}} <: ImmersedTopology{N,1}
    id::Int # bundle
    t::T
end

function VectorTopology(m::SimplexTopology)
    VectorTopology(iszero(bundle(m)) ? 0 : (global top_id+=1),m)
end
SimplexTopology(m::VectorTopology) = m.t

for fun ∈ (:totalelements,:elements,:subelements,:istotal,:isfull,:iscover,:fullimmersion,:vertices,:fullvertices)
    @eval $fun(m::VectorTopology) = $fun(SimplexTopology(m))
end
bundle(m::VectorTopology) = m.id
fulltopology(m::VectorTopology) = getindex.(Ref(m),OneTo(totalelements(m)))
topology(m::VectorTopology) = collect(m)
totalnodes(m::VectorTopology{N}) where N = (N-1)*totalnodes(SimplexTopology(m))
nodes(m::VectorTopology{N}) where N = (N-1)*nodes(SimplexTopology(m))

isdiscontinuous(m::VectorTopology) = false
isdisconnected(m::VectorTopology) = false

Base.size(m::VectorTopology) = size(subelements(m))
Base.length(m::VectorTopology) = elements(m)
Base.axes(m::VectorTopology) = axes(subelements(m))
function Base.getindex(m::VectorTopology{3},i::Int)
    ti = 2SimplexTopology(m)[i]
    return vcat(ti.-1,ti)
end
AbstractTensors.mdims(m::VectorTopology{N}) where N = N

getimage(m::VectorTopology,i) = getimage(SimplexTopology(m),i)
getfacet(m::VectorTopology,i) = getfacet(SimplexTopology(m),i)

function Base.getindex(m::VectorTopology,i::AbstractVector{Int})
    VectorTopology(bundle(m),SimplexTopology(m)[i])#,fullvertices(m))
end

(m::VectorTopology)(i::AbstractVector{Int}) = subtopology(m,i)
function subtopology(m::VectorTopology{N},i::AbstractVector{Int}) where N
    VectorTopology(bundle(m),subtopology(SimplexTopology(m),i))
end

getelement(m::VectorTopology{N,<:SimplexTopology{N,<:OneTo}} where N,i::Int) = m[i]
function getelement(m::VectorTopology{N,<:SimplexTopology{N,<:AbstractVector}} where N,i::Int)
    if iscover(m)
        m[i]
    else
        ti = 2SimplexTopology(m)[i]
        vcat(ti.-1,ti)
    end
end

subtopology(m::VectorTopology{N,<:SimplexTopology{N,<:OneTo}} where N) = topology(m)
function subtopology(m::VectorTopology{N,<:SimplexTopology{N,<:AbstractVector}} where N)
    iscover(m) ? topology(m) : getelement.(Ref(m),OneTo(elements(m)))
end

function subimmersion(m::VectorTopology)
    iscover(m) ? m : VectorTopology(subimmersion(SimplexTopology(m)))
end

refine(m::VectorTopology) = VectorTopology(bundle(m),refine(SimplexTopology(m)))=#

include("lagrange.jl")
include("quotient.jl")
include("grid.jl")
include("element.jl")

# Common

_axes(t::ImmersedTopology{N}) where N = (Base.OneTo(length(t)),Base.OneTo(N))

for top ∈ (:SimplexTopology,:DiscontinuousTopology,:LagrangeTopology)#,:VectorTopology)
    @eval begin
        # anything array-like gets summarized e.g. 10-element Array{Int64,1}
        Base.summary(io::IO, a::$top) = Base.array_summary(io, a, _axes(a))
        function Base.array_summary(io::IO, a::$top, inds::Tuple{Vararg{OneTo}})
            print(io, Base.dims2string(length.(inds)))
            print(io, iscover(a) ? "⊆" : "⊂", totalnodes(a), " ")
            Base.showarg(io, a, true)
        end
    end
end

end # module MeshTopology
