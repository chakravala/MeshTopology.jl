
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

# Multilinear topology

export MultilinearTopology, linearelement, linearelements, elementfun, elementfuns

abstract type MultilinearTopology{N} <: ImmersedTopology{N,1} end

function linearelement(l::AbstractVector,i)
    Values(l[i],l[i+1])
end
function linearelement(l::AbstractArray{T,2} where T,i,j)
    i1,j1 = i+1,j+1
    Values(l[i,j],l[i1,j],l[i1,j1],l[i,j1])
end
function linearelement(l::AbstractArray{T,3} where T,i,j,k)
    i1,j1,k1 = i+1,j+1,k+1
    Values(l[i,j,k],l[i1,j,k],l[i1,j1,k],l[i,j1,k],
           l[i,j,k1],l[i1,j,k1],l[i1,j1,k1],l[i,j1,k1])
end
function linearelement(l::AbstractArray{T,4} where T,i,j,k,w)
    i1,j1,k1,w1 = i+1,j+1,k+1,w+1
    Values(l[i,j,k,w],l[i1,j,k,w],l[i1,j1,k,w],l[i,j1,k,w],
           l[i,j,k1,w],l[i1,j,k1,w],l[i1,j1,k1,w],l[i,j1,k1,w],
           l[i,j1,k1,w1],l[i1,j1,k1,w1],l[i1,j,k1,w1],l[i,j,k1,w1],
           l[i,j1,k,w1],l[i1,j1,k,w1],l[i1,j,k,w1],l[i,j,k,w1])
end
function linearelement(l::AbstractArray{T,5} where T,i,j,k,w,v)
    i1,j1,k1,w1,v1 = i+1,j+1,k+1,w+1,v+1
    Values(l[i,j,k,w,v],l[i1,j,k,w,v],l[i1,j1,k,w,v],l[i,j1,k,w,v],
           l[i,j,k1,w,v],l[i1,j,k1,w,v],l[i1,j1,k1,w,v],l[i,j1,k1,w,v],
           l[i,j1,k1,w1,v],l[i1,j1,k1,w1,v],l[i1,j,k1,w1,v],l[i,j,k1,w1,v],
           l[i,j1,k,w1,v],l[i1,j1,k,w1,v],l[i1,j,k,w1,v],l[i,j,k,w1,v],
           l[i,j,k,w,v1],l[i1,j,k,w,v1],l[i1,j1,k,w,v1],l[i,j1,k,w,v1],
           l[i,j,k1,w,v1],l[i1,j,k1,w,v1],l[i1,j1,k1,w,v1],l[i,j1,k1,w,v1],
           l[i,j1,k1,w1,v1],l[i1,j1,k1,w1,v1],l[i1,j,k1,w1,v1],l[i,j,k1,w1,v1],
           l[i,j1,k,w1,v1],l[i1,j1,k,w1,v1],l[i1,j,k,w1,v1],l[i,j,k,w1,v1])
end

linearelements(l::AbstractVector) = linearelement.(l,length(l)-1)
linearelements(l::AbstractArray{T,2} where T,s=size(l)) = [linearelement(l,i,j) for i ∈ OneTo(s[1]-1), j ∈ OneTo(s[2]-1)]
linearelements(l::AbstractArray{T,3} where T,s=size(l)) = [linearelement(l,i,j,k) for i ∈ OneTo(s[1]-1), j ∈ OneTo(s[2]-1), k ∈ OneTo(s[3]-1)]
linearelements(l::AbstractArray{T,4} where T,s=size(l)) = [linearelement(l,i,j,k,w) for i ∈ OneTo(s[1]-1), j ∈ OneTo(s[2]-1), k ∈ OneTo(s[3]-1), w ∈ OneTo(s[3]-1)]
linearelements(l::AbstractArray{T,5} where T,s=size(l)) = [linearelement(l,i,j,k,w,v) for i ∈ OneTo(s[1]-1), j ∈ OneTo(s[2]-1), k ∈ OneTo(s[3]-1), w ∈ OneTo(s[4]-1), v ∈ OneTo(s[5]-1)]

linearelements(m::QuotientTopology) = linearelements(LinearIndices(m),m)
linearelements(l::LinearIndices,m::QuotientTopology) = linearelements(elementfuns(l,m))
linearelement(m::QuotientTopology,ij...) = linearelement(LinearIndices(m),m,ij...)
function linearelement(l::LinearIndices{1},m::QuotientTopology{1},i)
    Values(elementfun(l,m,i),elementfun(l,m,i+1))
end
function linearelement(l::LinearIndices{2},m::QuotientTopology{2},i,j)
    i1,j1 = i+1,j+1
    Values(elementfun(l,m,i,j),elementfun(l,m,i1,j),elementfun(l,m,i1,j1),elementfun(l,m,i,j1))
end
function linearelement(l::LinearIndices{3},m::QuotientTopology{3},i,j,k)
    i1,j1,k1 = i+1,j+1,k+1
    Values(elementfun(l,m,i,j,k),elementfun(l,m,i1,j,k),elementfun(l,m,i1,j1,k),elementfun(l,m,i,j1,k),
           elementfun(l,m,i,j,k1),elementfun(l,m,i1,j,k1),elementfun(l,m,i1,j1,k1),elementfun(l,m,i,j1,k1))
end
function linearelement(l::LinearIndices{4},m::QuotientTopology{4},i,j,k,w)
    i1,j1,k1,w1 = i+1,j+1,k+1,w+1
    Values(elementfun(l,m,i,j,k,w),elementfun(l,m,i1,j,k,w),elementfun(l,m,i1,j1,k,w),elementfun(l,m,i,j1,k,w),
           elementfun(l,m,i,j,k1,w),elementfun(l,m,i1,j,k1,w),elementfun(l,m,i1,j1,k1,w),elementfun(l,m,i,j1,k1,w),
           elementfun(l,m,i,j1,k1,w1),elementfun(l,m,i1,j1,k1,w1),elementfun(l,m,i1,j,k1,w1),elementfun(l,m,i,j,k1,w1),
           elementfun(l,m,i,j1,k,w1),elementfun(l,m,i1,j1,k,w1),elementfun(l,m,i1,j,k,w1),elementfun(l,m,i,j,k,w1))
end
function linearelement(l::LinearIndices{5},m::QuotientTopology{5},i,j,k,w,v)
    i1,j1,k1,w1,v1 = i+1,j+1,k+1,w+1,v+1
    Values(elementfun(l,m,i,j,k,w,v),elementfun(l,m,i1,j,k,w,v),elementfun(l,m,i1,j1,k,w,v),elementfun(l,m,i,j1,k,w,v),
           elementfun(l,m,i,j,k1,w,v),elementfun(l,m,i1,j,k1,w,v),elementfun(l,m,i1,j1,k1,w,v),elementfun(l,m,i,j1,k1,w,v),
           elementfun(l,m,i,j1,k1,w1,v),elementfun(l,m,i1,j1,k1,w1,v),elementfun(l,m,i1,j,k1,w1,v),elementfun(l,m,i,j,k1,w1,v),
           elementfun(l,m,i,j1,k,w1,v),elementfun(l,m,i1,j1,k,w1,v),elementfun(l,m,i1,j,k,w1,v),elementfun(l,m,i,j,k,w1,v),
           elementfun(l,m,i,j,k,w,v1),elementfun(l,m,i1,j,k,w,v1),elementfun(l,m,i1,j1,k,w,v1),elementfun(l,m,i,j1,k,w,v1),
           elementfun(l,m,i,j,k1,w,v1),elementfun(l,m,i1,j,k1,w,v1),elementfun(l,m,i1,j1,k1,w,v1),elementfun(l,m,i,j1,k1,w,v1),
           elementfun(l,m,i,j1,k1,w1,v1),elementfun(l,m,i1,j1,k1,w1,v1),elementfun(l,m,i1,j,k1,w1,v1),elementfun(l,m,i,j,k1,w1,v1),
           elementfun(l,m,i,j1,k,w1,v1),elementfun(l,m,i1,j1,k,w1,v1),elementfun(l,m,i1,j,k,w1,v1),elementfun(l,m,i,j,k,w1,v1))
end

elementfuns(m::QuotientTopology,s::Tuple=size(m)) = elementfuns(LinearIndices(m),m,s)
elementfuns(l::LinearIndices,m::QuotientTopology,s::Tuple=size(m)) = l
elementfuns(l::LinearIndices{1},m::OpenTopology{1},s::Tuple=size(m)) = l
elementfuns(l::LinearIndices{2},m::OpenTopology{2},s::Tuple=size(m)) = l
elementfuns(l::LinearIndices{3},m::OpenTopology{3},s::Tuple=size(m)) = l
elementfuns(l::LinearIndices{4},m::OpenTopology{4},s::Tuple=size(m)) = l
elementfuns(l::LinearIndices{5},m::OpenTopology{5},s::Tuple=size(m)) = l
function elementfuns(l::LinearIndices{1},m::QuotientTopology{1},s::Tuple=size(m))
    Int[elementfun(l,m,i) for i ∈ OneTo(s[1])]
end
function elementfuns(l::LinearIndices{2},m::QuotientTopology{2},s::Tuple=size(m))
    out = Int[elementfun(l,m,i,j) for i ∈ OneTo(s[1]), j ∈ OneTo(s[2])]
    isone(m.c[1]) && (out[1,:] .= 1)
    isone(m.c[2]) && (out[end,:] .= out[end,1])
    isone(m.c[3]) && (out[:,1] .= 1)
    isone(m.c[4]) && (out[:,end] .= out[1,end])
    return out
end
function elementfuns(l::LinearIndices{3},m::QuotientTopology{3},s::Tuple=size(m))
    out = Int[elementfun(l,m,i,j,k) for i ∈ OneTo(s[1]), j ∈ OneTo(s[2]), k ∈ OneTo(s[3])]
    isone(m.c[1]) && (out[1,:,:] .= 1)
    isone(m.c[2]) && (out[end,:,:] .= out[end,1,1])
    isone(m.c[3]) && (out[:,1,:] .= 1)
    isone(m.c[4]) && (out[:,end,:] .= out[1,end,1])
    isone(m.c[5]) && (out[:,:,1] .= 1)
    isone(m.c[6]) && (out[:,:,end] .= out[1,1,end])
    return out
end
function elementfuns(l::LinearIndices{4},m::QuotientTopology{4},s::Tuple=size(m))
    out = Int[elementfun(l,m,i,j,k,w) for i ∈ OneTo(s[1]), j ∈ OneTo(s[2]), k ∈ OneTo(s[3]), w ∈ OneTo(s[4])]
    isone(m.c[1]) && (out[1,:,:,:] .= 1)
    isone(m.c[2]) && (out[end,:,:,:] .= out[end,1,1,1])
    isone(m.c[3]) && (out[:,1,:,:] .= 1)
    isone(m.c[4]) && (out[:,end,:,:] .= out[1,end,1,1])
    isone(m.c[5]) && (out[:,:,1,:] .= 1)
    isone(m.c[6]) && (out[:,:,end,:] .= out[1,1,end,1])
    isone(m.c[7]) && (out[:,:,:,1] .= 1)
    isone(m.c[8]) && (out[:,:,:,end] .= out[1,1,1,end])
    return out
end
function elementfuns(l::LinearIndices{5},m::QuotientTopology{5},s::Tuple=size(m))
    out = Int[elementfun(l,m,i,j,k,w,v) for i ∈ OneTo(s[1]), j ∈ OneTo(s[2]), k ∈ OneTo(s[3]), w ∈ OneTo(s[4]), v ∈ OneTo(s[5])]
    isone(m.c[1]) && (out[1,:,:,:,:] .= 1)
    isone(m.c[2]) && (out[end,:,:,:,:] .= out[end,1,1,1,1])
    isone(m.c[3]) && (out[:,1,:,:,:] .= 1)
    isone(m.c[4]) && (out[:,end,:,:,:] .= out[1,end,1,1,1])
    isone(m.c[5]) && (out[:,:,1,:,:] .= 1)
    isone(m.c[6]) && (out[:,:,end,:,:] .= out[1,1,end,1,1])
    isone(m.c[7]) && (out[:,:,:,1,:] .= 1)
    isone(m.c[8]) && (out[:,:,:,end,:] .= out[1,1,1,end,1])
    isone(m.c[9]) && (out[:,:,:,:,1] .= 1)
    isone(m.c[10]) && (out[:,:,:,:,end] .= out[1,1,1,1,end])
    return out
end

elementfun(m::QuotientTopology,ij...) = elementfun(LinearIndices(m),m,ij...)
function elementfun(l::LinearIndices,m::QuotientTopology,ij...)
    out1 = getlinear(l,m,Val(0),ij...)
    out2 = getindex(l,ij...)
    out1<out2 ? out1 : out2
end

mycollect2(m::QuotientTopology{2},N=Val(0),s=size(m)) = [getindex(m,N,i,j) for i ∈ OneTo(s[1]), j ∈ OneTo(s[2])]
mycollect(m::QuotientTopology{2},N=Val(0),s=size(m)) = [getlinear(m,N,i,j) for i ∈ OneTo(s[1]), j ∈ OneTo(s[2])]

#elementfun.(Ref(li),mycollect(box))
#elementfun.(Ref(li),collect(box))

#bounds(i,n) = (i > 0) && (i ≤ n)

getlinear(l,m::QuotientTopology,N::Val,ij...) = getindex(l,ij...)
getlinear(l,m::QuotientTopology{1},::Val,i::Int) = getindex(m,i)
function getlinear(l,m::QuotientTopology{2},N::Val{n},i::Int,j::Int) where n
    s = size(m)
    n1,n2 = @inbounds (s[1],s[2])
    isi,isj = (bounds(i,n1,N,Val(1)),bounds(j,n2,N,Val(2)))
    if isj && !isi
        if i < 2
            #return Values(i,j)
            r = @inbounds m.r[1]
            if !iszero(r)
                p = @inbounds m.p[r]
                isodd(p) && (return getindex(l,location(m.p,m.q,r,s,i,j)...))
            end
        else
            r = @inbounds m.r[2]
            !iszero(r) && (return getindex(l,location(m.p,m.q,r,n1,s,i,j)...))
        end
    elseif isi && !isj
        if j < 2
            #return Values(i,j)
            r = @inbounds m.r[3]
            if !iszero(r)
                p = @inbounds m.p[r]
                isodd(p) && (return getindex(l,location(m.p,m.q,r,s,j,i)...))
            end
        else
            r = @inbounds m.r[4]
            !iszero(r) && (return getindex(l,location(m.p,m.q,r,n2,s,j,i)...))
        end
    elseif !isi && !isj && iszero(n)
        out1 = getindex(m,Val(1),i,j)
        out2 = getindex(m,Val(2),i,j)
        return getindex(l,min.(out1,out2)...)
    end
    return getindex(l,Values(i,j)...)
end

# BilinearTopology

export BilinearTopology, elementsplit, elementquad, elementtri

struct BilinearTopology{Q<:QuotientTopology{2},P,V} <: MultilinearTopology{4}
    m::Q
    q::Vector{Values{4,Int}} # quad
    t::Vector{Values{3,Int}} # tri
    i::P # vertices
    #p::Int # nodes
    v::V # verticesinv
    iq::Vector{Int} # quad id
    it::Vector{Int} # tri id
    s::Vector{Pair{Int,Int}} # elementsplit
end

MultilinearTopology(m::QuotientTopology{2}) = BilinearTopology(m)
function BilinearTopology(m::QuotientTopology{2})
    efs = elementfuns(m)
    q,t,iq,it = detect_tri(vec(linearelements(efs)))
    i = vertices(efs)
    BilinearTopology(m,q,t,i,to_verticesinv(efs),iq,it,elementsplit(iq,it))
end

QuotientTopology(t::BilinearTopology) = t.m
vertices(t::BilinearTopology) = t.i
verticesinv(t::BilinearTopology) = t.v
nodes(t::BilinearTopology) = length(verticesinv(t))
elementsplit(t::BilinearTopology) = t.s
elementquad(t::BilinearTopology) = t.iq
elementtri(t::BilinearTopology) = t.it

function detect_tri(quad::Vector{Values{4,Int}})
    tri = Vector{Values{3,Int}}()
    iq = collect(OneTo(length(quad)))
    it = Vector{Int}()
    i = 1
    while i ≤ length(quad)
        q = quad[i]
        if @inbounds q[1]==q[2]
            push!(it,iq[i])
            deleteat!(iq,i)
            deleteat!(quad,i)
            push!(tri,@inbounds Values(q[2],q[3],q[4]))
        elseif @inbounds q[2]==q[3]
            push!(it,iq[i])
            deleteat!(iq,i)
            deleteat!(quad,i)
            push!(tri,@inbounds Values(q[1],q[2],q[4]))
        elseif @inbounds q[3]==q[4]
            push!(it,iq[i])
            deleteat!(iq,i)
            deleteat!(quad,i)
            push!(tri,@inbounds Values(q[1],q[2],q[3]))
        elseif @inbounds q[4]==q[1]
            push!(it,iq[i])
            deleteat!(iq,i)
            deleteat!(quad,i)
            push!(tri,@inbounds Values(q[1],q[2],q[3]))
        else
            i += 1
        end
    end
    return quad,tri,iq,it
end
function elementsplit(iq,it)
    nq,nt = length(iq),length(it)
    out = Vector{Pair{Int,Int}}(undef,nq+nt)
    for j ∈ OneTo(nq)
        i = iq[j]
        out[i] = 4 => j
    end
    for j ∈ OneTo(nt)
        i = it[j]
        out[i] = 3 => j
    end
    return out
end

to_verticesinv(m) = unique(vec(m))
to_verticesinv(m::LinearIndices) = OneTo(length(m))
verticesinv(m::OpenTopology) = OneTo(length(m))
verticesinv(m::QuotientTopology) = unique(vec(elementfuns(m)))
function duplicates(m::QuotientTopology)
    li = LinearIndices(m)
    setdiff(vec(li),vec(elementfuns(li,m)))
end
function duplicatemap(m::QuotientTopology)
    li = LinearIndices(m)
    els = vec(elementfuns(li,m))
    out = setdiff(OneTo(length(li)),els)
    out.=>els[out]
end
function uniquemap(m::QuotientTopology)
    els = vec(elementfuns(m))
    out = unique(els)
    out.=>OneTo(length(out))
end
vertices(m::QuotientTopology) = vertices(elementfuns(m))
vertices(elm::LinearIndices) = elm
function vertices(elm::Array{Int})
    els = vec(elm)
    dup = setdiff(OneTo(length(els)),els)
    unq = unique(els)
    out = zeros(Int,size(elm))
    out[unq] .= OneTo(length(unq))
    out[dup] .= out[els[dup]]
    return out
end

