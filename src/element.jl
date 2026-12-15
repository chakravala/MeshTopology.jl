
#   This file is part of MeshTopology.jl
#   It is licensed under the AGPL license
#   MeshTopology Copyright (C) 2019 Michael Reed
#       _           _                         _
#      | |         | |                       | |
#   ___| |__   __ _| | ___ __ __ ___   ____ _| | __ _
#  / __| '_ \ / _` | |/ / '__/ _` \ \ / / _` | |/ _` |
# | (__| | | | (_| |   <| | | (_| |\ V / (_| | | (_| |
#  \___|_| |_|\__,_|_|\_\_|  \__,_| \_/ \__,_|_|\__,_|
#
#   https://github.com/chakravala
#   https://crucialflow.com

export edges, edgesindices, neighbors, interp
export value, edgelengths, laplacian, weights
export boundary, interior, incidence, degrees, edges, faces, facets
export adjacency, antiadjacency, facetsigns, select, rms, unbundle
#import Grassmann: norm, column, columns, points
using Base.Threads
import Leibniz

#initedges(n::Int) = SimplexTopology(Values{2,Int}.(OneTo(n-1),2:n),Base.OneTo(n))

column(t,i=1) = getindex.(value(t),i)
columns(t,i=1,j=mdims(Manifold(t))) = column.(Ref(value(t)),countvalues(i,j))

columns(t::ImmersedTopology{N},i=1) where N = columns(topology(t))
columns(t::AbstractVector{<:Values{N}},i=1) where N = column.(Ref(t),countvalues(i,N))

reducedcolumns(m::SimplexTopology) = iscover(m) ? columns(m) : columns(subtopology(m))

vertices(e::ImmersedTopology{1,1}) = column(e)
const pointset = vertices
function vertices(e::ImmersedTopology{N,1}) where N
    out = Int[]
    mx = 0
    for i ∈ e
        for k ∈ i
            if k ∉ out
                k > mx && (mx = k)
                push!(out,k)
            end
        end
    end
    n = length(out)
    mx≠n ? out : Base.OneTo(n)
end

antiadjacency(t,cols=reducedcolumns(t),n=nodes(t)) = (A = sparse(t,cols,n); A-transpose(A))
adjacency(t,cols=reducedcolumns(t),n=nodes(t)) = (A = sparse(t,cols,n); A+transpose(A))
#=function SparseArrays.sparse(t::SimplexTopology,cols::Values{N}=reducedcolumns(t),np::Int=nodes(t)) where N
    A = spzeros(Int,np,np)
    for c ∈ Grassmann.combo(N,2)
        A += @inbounds sparse(cols[c[1]],cols[c[2]],1,np,np)
    end
    return A
end=#

edges(t,cols::Values,np=totalnodes(t)) = edges(t,adjacency(t,cols,np))
edges(t::SimplexTopology{2}) = t
edges(t::SimplexTopology{2},cols::Values) = t
edges(t::SimplexTopology{2},adj::AbstractMatrix) = t
function edges(t::SimplexTopology,adj::AbstractMatrix=adjacency(t,columns(t),totalnodes(t)))
    SimplexTopology(0,edgetopology(adj),refnodes(t))
end
edgetopology(t) = edgetopology(adjacency(t,columns(immersion(t)),totalnodes(t)))
function edgetopology(adj::AbstractMatrix=adjacency(t))
    f = findall((!)∘iszero,LinearAlgebra.triu(adj))
    Values{2,Int}[Values{2,Int}(@inbounds f[n].I) for n ∈ 1:length(f)]
end
function edges(t::DiscontinuousTopology{3},args...)
    nt = elements(t)
    out = Vector{Values{2,Int}}(undef,3nt)
    for i ∈ 1:nt
        ti = t[i]
        n = 3(i-1)
        out[n+1] = Values(ti[1],ti[2])
        out[n+2] = Values(ti[2],ti[3])
        out[n+3] = Values(ti[3],ti[1])
    end
    return SimplexTopology(0,out,OneTo(3nt),3nt)
end

function facetsinterior(t::SimplexTopology{M}) where M
    N = M-1
    #N == 0 && (return [countvalues(2,1)],Int[])
    out = Values{N,Int}[]
    bnd = Int[]
    for i ∈ topology(t)
        for w ∈ Values{N}.(Leibniz.combinations(sort(i),N))
            j = findfirst(isequal(w),out)
            isnothing(j) ? push!(out,w) : push!(bnd,j)
        end
    end
    return SimplexTopology(0,out,vertices(t),refnodes(t)),bnd
end
facets(t) = faces(t,Val(sdims(t)-1))
facets(t,h) = faces(t,h,Val(sdims(t)-1))
faces(t::Tuple,v,g=identity) = faces(t[1],t[2],v,g)
faces(t,N::Int) = faces(t,Val(N))
function faces(t::SimplexTopology{M},::Val{N}) where {N,M}
    ver = vertices(t)
    N == M && (return t)
    N == 2 && (return edges(t))
    N == 1 && (return SimplexTopology(Values.(ver),ver,refnodes(t)))
    #N == 0 && (return countvalues(2,1))
    out = Values{N,Int}[]
    for i ∈ topology(t)
        for w ∈ Values{N}.(Leibniz.combinations(sort(i),N))
            w ∉ out && push!(out,w)
        end
    end
    return SimplexTopology(0,out,ver,refnodes(t))
end
function _facetsindices(t::SimplexTopology{M}) where M
    N = M-1
    ver = vertices(t)
    N == 2 && (e = edges(t); return (e,edgesindices(t,e)))
    #N == 1 && (return SimplexTopology(Values.(ver),ver,refnodes(t)))
    #N == 0 && (return countvalues(2,1))
    out = Values{N,Int}[]
    outi = zeros(Values{M,Int},elements(t))
    bas = Values([Int.(isequal(j).(countvalues(1,M))) for j ∈ countvalues(1,M)])
    fw = countvalues(1,M)
    bw = reverse(fw) # reverse order for opposing edge vertex
    for i ∈ OneTo(elements(t))
        c = Values{N}.(Leibniz.combinations(topology(t)[i],N))
        for j ∈ fw
            cj = @inbounds sort(c[j])
            k = findfirst(isequal(cj),out)
            if isnothing(k)
                push!(out,cj)
                outi[i] += length(out)*bas[bw[j]]
            else
                outi[i] += k*bas[bw[j]]
            end
        end
    end
    ne = length(out)
    return SimplexTopology(0,out,ver,refnodes(t)),SimplexTopology(0,outi,OneTo(ne),ne)
end
function faces(t::SimplexTopology{M},h,::Val{N},g=identity) where {N,M}
    #N == 0 && (return [countvalues(1,N)],Int[sum(h)])
    out = Values{N,Int}[]
    bnd = Int[]
    vec = zeros(Variables{M,Int})
    val = N+1==M ? value(∂(Submanifold(N+1)(I))) : ones(Values{binomial(M,N)})
    bin = countvalues(1,binomial(M,N))
    top = topology(t)
    for i ∈ 1:length(t)
        vec[:] = @inbounds top[i]
        par = Leibniz.indexparity!(vec)
        w = Values{N,Int}.(Leibniz.combinations(par[2],N))
        for k ∈ bin
            j = findfirst(isequal(w[k]),out)
            v = h[i]*(par[1] ? -val[k] : val[k])
            if isnothing(j)
                push!(out,w[k])
                push!(bnd,g(v))
            else
                bnd[j] += g(v)
            end
        end
    end
    return SimplexTopology(0,out,refnodes(t)),bnd
end

#∂(t::Values{N,<:Tuple}) where N = ∂.(t)
#∂(t::Values{N,<:Vector}) where N = ∂.(t)
#=Grassmann.∂(t::Tuple{<:SimplexTopology,Vector{Int}}) = ∂(t[1],t[2])
function Grassmann.∂(t::SimplexTopology,u::Vector{Int})
    top,bnd = facets(t,u)
    top[findall((!)∘iszero,bnd)]
end
function Grassmann.∂(t::SimplexTopology{N}) where N
    if N≠3
        top,bnd = facetsinterior(t)
        top[setdiff(OneTo(length(top)),bnd)]
    else
        edges(t,adjacency(t).%2)
    end
end=#
#=function ∂(t::Vector{<:Values})
    f = facets(t,ones(Int,length(t)))
    f[1][findall((!)∘iszero,f[2])]
end=#

function AbstractTensors.complement(t::SimplexTopology)
    fullimmersion(t)[setdiff(1:totalelements(t),subelements(t))]
end

#import Grassmann: Leibniz
@generated skeleton(t::SimplexTopology{N}) where N = :(faces.(Ref(t),Ref(ones(Int,elements(t))),$(Val.(countvalues(1,N+1))),abs))
#@generated skeleton(t::SimplexTopology{N}) where N = :(faces.(Ref(t),$(Val.(countvalues(1,N+1)))))

isedge(e) = t -> isedge(e,t)
isedge(e,t) = prod(e .∈ Ref(t))
function discontinuousboundary(dt,e)
    t = SimplexTopology(dt)
    out = copy(topology(e))
    for i ∈ OneTo(elements(e))
        ei = e[i]
        j = findfirst(isedge(ei),topology(t))
        out[i] = dt[j][invmap.(Ref(topology(t)[j]),ei)]
    end
    SimplexTopology(out,totalnodes(dt))
end

#=const array_cache = (Array{T,2} where T)[]
const array_top_cache = (Array{T,2} where T)[]
array(m::Vector{<:Chain}) = [m[i][j] for i∈1:length(m),j∈1:mdims(Manifold(m))]
array(m::Vector{<:Values{N,Int}}) where N = Int[m[i][j] for i∈1:length(m),j∈1:N]
array(m::SubArray) = array(Array(m))
array(m::SimplexBundle) = array(fullcoordinates(m))
array!(m::SimplexBundle) = array!(fullcoordinates(m))
function array(m::SimplexTopology)
    B = bundle(m)
    if iszero(B)
        if isfull(m)
            return array(fulltopology(m))
        else
            return view(array(fulltopology(m)),subelements(m),:)
        end
    end
    for k ∈ length(array_top_cache):B
        push!(array_top_cache,Array{Any,2}(undef,0,0))
    end
    isempty(array_top_cache[B]) && (array_top_cache[B] = array(fulltopology(m)))
    return isfull(m) ? array_top_cache[B] : view(array_top_cache[B],subelements(m),:)
end
function array(m::DiscontinuousTopology)
    B = bundle(m)
    if iszero(B)
        return array(topology(m))
    end
    for k ∈ length(array_top_cache):B
        push!(array_top_cache,Array{Any,2}(undef,0,0))
    end
    isempty(array_top_cache[B]) && (array_top_cache[B] = array(fulltopology(m)))
    return isfull(m) ? array_top_cache[B] : view(array_top_cache[B],subelements(m),:)
end
function array!(m::SimplexTopology)
    B = bundle(m)
    length(array_top_cache) ≥ B && (array_top_cache[B] = Array{Any,2}(undef,0,0))
end
function array!(m::DiscontinuousTopology)
    B = bundle(m)
    length(array_top_cache) ≥ B && (array_top_cache[B] = Array{Any,2}(undef,0,0))
end
function array(m::PointCloud)
    B = bundle(m)
    iszero(B) && (return array(points(m)))
    for k ∈ length(array_cache):B
        push!(array_cache,Array{Any,2}(undef,0,0))
    end
    isempty(array_cache[B]) && (array_cache[B] = array(points(m)))
    return array_cache[B]
end
function array!(m::PointCloud)
    B = bundle(m)
    length(array_cache) ≥ B && (array_cache[B] = Array{Any,2}(undef,0,0))
end

const submesh_cache = (Array{T,2} where T)[]
submesh(m) = [m[i][j] for i∈1:length(m),j∈countvalues(2,mdims(Manifold(m)))]
submesh!(m::SimplexBundle) = submesh!(fullcoordinates(m))
function submesh(m::SimplexBundle)
    out = submesh(fullcoordinates(m))
    (isdiscontinuous(m) ? isdisconnected(m) : iscover(m)) ? out : view(out,vertices(m),:)
end
function submesh(m::PointCloud)
    B = bundle(m)
    iszero(B) && (return submesh(points(m)))
    for k ∈ length(submesh_cache):B
        push!(submesh_cache,Array{Any,2}(undef,0,0))
    end
    isempty(submesh_cache[B]) && (submesh_cache[B] = submesh(points(m)))
    return submesh_cache[B]
end
function submesh!(m::PointCloud)
    B = bundle(m)
    length(submesh_cache) ≥ B && (submesh_cache[B] = Array{Any,2}(undef,0,0))
end=#

for T ∈ (:Values,:Variables)
    @eval function assemblelocal!(M,mat,m,tk::$T{N}) where N
        l = countvalues(1,N)
        for i ∈ l, j ∈ l
            M[tk[i],tk[j]] += mat[i,j]*m
        end
    end
    @eval function assemblelocal!(M,mat,tk::$T{N}) where N
        l = countvalues(1,N)
        for i ∈ l, j ∈ l
            M[tk[i],tk[j]] += mat[i,j]
        end
    end
end

weights(t::SimplexTopology) = inv.(degrees(t))
weights(t::SimplexTopology,B::SparseMatrixCSC) = inv.(degrees(t,B))
degrees(t::SimplexTopology,B::SparseMatrixCSC) = B*ones(Int,totalnodes(t)) #B=incidence(t)
function degrees(t::SimplexTopology,f=nothing)
    b = zeros(Int,totalnodes(t))
    for tk ∈ topology(t)
        b[tk] .+= 1
    end
    return b
end

function assembleincidence(t::ImmersedTopology,f::AbstractVector,m::AbstractVector,::Val{T}=Val{false}()) where T
    typ = fibertype(T ? m : f)
    b = zeros(typ<:Int ? Float64 : typ,totalnodes(t))
    for k ∈ 1:elements(t)
        tk = t[k]
        b[tk] .+= fiber(f)[tk].*fiber(m)[k]
    end
    return b
end
function incidence(t::ImmersedTopology,cols::Values{N}=columns(t)) where N
    np,nt = totalnodes(t),elements(t)
    A = spzeros(Int,np,nt)
    for i ∈ countvalues(1,N)
        A += sparse(cols[i],1:nt,1,np,nt)
    end
    return A
end # node-element incidence, A[i,j]=1 -> i∈t[j]

interp(t,B::SparseMatrixCSC=incidence(t)) = Diagonal(weights(t,B))*B
interp(t::DiscontinuousTopology,b,w) = interp(t,b)
interp(t::DiscontinuousTopology,b) = view(b,discontinuousvertices(t))
interp(t::SimplexTopology,b,w=weights(t)) = assembleincidence(t,w,b,Val(true))
pretni(t,B::SparseMatrixCSC=incidence(t)) = interp(t,sparse(B'))
pretni(t,ut) = means(t,ut) #interp(t,ut,B::SparseMatrixCSC) = B*ut

invmap(t::Values{3,Int},n::Int) = n == t[1] ? 1 : n == t[2] ? 2 : 3
findmissing(n::Values{2,Int}) = 1 ∉ n ? 1 : 2 ∉ n ? 2 : 3

interior(e) = interior(totalnodes(e),vertices(e))
interior(fixed,neq) = sort!(setdiff(1:neq,fixed))

facesindices(t) = sdims(t) == 3 ? edgesindices(t) : throw(error())

function edgesindices(t::SimplexTopology,et::SimplexTopology{2}=edges(t))
    np,nt,ne = nodes(t),elements(t),totalelements(et)
    A = sparse(columns(et)...,OneTo(ne),np,np); A += A'
    ei = [localedge(A,t[n]) for n ∈ 1:nt]
    SimplexTopology(0,ei,OneTo(ne),ne)
end
function localedge(A,v::Values{2})
    v1,v2 = @inbounds (v[1],v[2])
    Values(A[v1,v2])
end
function localedge(A,v::Values{3})
    v1,v2,v3 = @inbounds (v[1],v[2],v[3])
    Values(A[v2,v3],A[v1,v3],A[v1,v2])
end
function localedge(A,v::Values{4})
    v1,v2,v3,v4 = @inbounds (v[1],v[2],v[3],v[4])
    Values(A[v1,v2],A[v1,v3],A[v1,v4],A[v2,v3],A[v2,v4],A[v3,v4])
end
function localedge(A,v::Values{5})
    v1,v2,v3,v4,v5 = @inbounds (v[1],v[2],v[3],v[4],v[5])
    Values(A[v1,v2],A[v1,v3],A[v1,v4],A[v1,v5],
        A[v2,v3],A[v2,v4],A[v2,v5],A[v3,v4],A[v3,v5],A[v4,v5])
end

function neighbor(k::Int,ab...)::Int
    n = setdiff(intersect(ab...),k)
    isempty(n) ? 0 : n[1]
end

@generated function neighbors(A::SparseMatrixCSC,tk::Values{N},k) where N
    F = x->x>0
    N1 = countvalues(1,N)
    x = Values{N}([Symbol(:x,i) for i ∈ N1])
    f = Values{N}([:(findall($F,A[:,tk[$i]])) for i ∈ N1])
    b = Values{N}([Expr(:call,:neighbor,:k,x[setdiff(N1,i)]...) for i ∈ N1])
    Expr(:block,Expr(:(=),Expr(:tuple,x...),Expr(:tuple,f...)),
        Expr(:call,:Values,b...))
end

neighbors(t::DiscontinuousTopology) = neighbors(SimplexTopology(t))
neighbors(t::DiscontinuousTopology,n2e) = neighbors(SimplexTopology(t),n2e)
function neighbors(t::SimplexTopology{N},n2e=incidence(t)) where N
    A = sparse(n2e')
    nt = elements(t)
    n = Vector{Values{N,Int}}(undef,nt)
    @threads for k ∈ 1:nt
        n[k] = neighbors(A,t[k],k)
    end
    return n
end

facetsign(i::Int,ni) = i<ni ? 1 : -1
facetsigns(i::Values,ni) = facetsign.(i,ni)
facetsigns(t::SimplexTopology,nbrs=neighbors(t)) = facetsigns.(nbrs,OneTo(elements(t)))

edgesigns(i::Values{2,Int}) = @inbounds i[1] < i[2] ? 1 : -1
edgesigns(i::Values{3,Int}) = @inbounds Values(i[2]<i[3] ? 1 : -1,i[3]<i[1] ? 1 : -1,i[1]<i[2] ? 1 : -1)
edgesigns(i::Values{4,Int}) = @inbounds Values(i[1]<i[2] ? 1 : -1,i[1]<i[3] ? 1 : -1,i[1]<i[4] ? 1 : -1,i[2]<i[3] ? 1 : -1,i[2]<i[4] ? 1 : -1,i[3]<i[4] ? 1 : -1)
edgesigns(i::Values{5,Int}) = @inbounds Values(i[1]<i[2] ? 1 : -1,i[1]<i[3] ? 1 : -1,i[1]<i[4] ? 1 : -1,i[1]<i[5] ? 1 : -1,i[2]<i[3] ? 1 : -1,i[2]<i[4] ? 1 : -1,i[2]<i[5] ? 1 : -1,i[3]<i[4] ? 1 : -1,i[3]<i[5] ? 1 : -1,i[4]<i[5] ? 1 : -1)

facets(i::Values{2,Int}) = @inbounds Values(Values(i[2]),Values(i[1]))
facets(i::Values{3,Int}) = @inbounds Values(Values(i[2],i[3]),Values(i[3],i[1]),Values(i[1],i[2]))
facets(i::Values{4,Int}) = @inbounds Values(Values(i[2],i[3],i[4]),Values(i[4],i[3],i[1]),Values(i[1],i[2],i[4]),Values(i[3],i[2],i[1]))
facets(i::Values{5,Int}) = @inbounds Values(Values(i[2],i[3],i[4],i[5]),Values(i[5],i[3],i[2],i[1]),Values(i[1],i[2],i[4],i[5]),Values(i[5],i[4],i[3],i[1]),Values(i[1],i[2],i[3],i[4],i[5]))

# LagrangeBundle

# refinement

refinement(t::LagrangeTriangles{1}) = cornertopology(t)
function refinement(t::LagrangeTriangles)
    out = reduce(vcat,refinetriangle.(topology(t)))
    SimplexTopology(0,out,vertices(t),nodes(t))
end

refinetriangle(t::Values{3}) = [t]
function refinetriangle(t::Values{6})
    [Values(t[1],t[6],t[5]),
     Values(t[2],t[4],t[6]),
     Values(t[3],t[5],t[4]),
     Values(t[4],t[5],t[6])]
end

function refinetriangle(t::Values{10})
    [Values(t[1],t[8],t[7]),
     Values(t[2],t[4],t[9]),
     Values(t[3],t[6],t[5]),
     Values(t[8],t[9],t[10]),
     Values(t[9],t[4],t[10]),
     Values(t[4],t[5],t[10]),
     Values(t[5],t[6],t[10]),
     Values(t[6],t[7],t[10]),
     Values(t[7],t[8],t[10])]
end
function refinetriangle(t::Values{15})
    [Values(t[1],t[10],t[9]),
     Values(t[2],t[4],t[12]),
     Values(t[3],t[7],t[6]),
     Values(t[11],t[12],t[15]),
     Values(t[12],t[4],t[15]),
     Values(t[4],t[5],t[15]),
     Values(t[5],t[6],t[14]),
     Values(t[6],t[7],t[14]),
     Values(t[7],t[8],t[14]),
     Values(t[8],t[9],t[13]),
     Values(t[9],t[10],t[13]),
     Values(t[10],t[11],t[13]),
     Values(t[11],t[15],t[13]),
     Values(t[5],t[14],t[15]),
     Values(t[8],t[13],t[14]),
     Values(t[13],t[15],t[14])]
end

# refine tetrahedron

refinement(t::LagrangeTetrahedra{1}) = cornertopology(t)
function refinement(t::LagrangeTetrahedra)
    out = reduce(vcat,refinetetrahedron.(topology(t)))
    SimplexTopology(0,out,vertices(t),nodes(t))
end

refinetetrahedron(t::Values{4}) = [t]

#= simplex permutations

_sortperm(v::Values) = _sortperm(v...)
_sortperm(a,b) = a < b ? Values(1,2) : Values(2,1)
function _sortperm(a,b,c)
    if a < b
        if a < c
            b < c ? Values(1,2,3) : Values(1,3,2)
        else # c < a
            Values(2,3,1)
        end
    else # b < a
        if b < c
            a < c ? Values(2,1,3) : Values(3,1,2)
        else # c < b
            Values(3,2,1)
        end
    end
end
function _sortperm(a,b,c,d)
    if a > b
        if b > c
            if d > b
                d > a ? Values(3,2,1,4) : Values(4,2,1,3)
            else
                d > c ? Values(4,3,1,2) : Values(4,3,2,1)
            end
        else
            if a > c
                if d > c
                    d > a ? Values(3,1,2,4) : Values(4,1,2,3)
                else
                    d > b ? Values(4,1,3,2) : Values(4,2,3,1)
                end
            else
                if d > a
                    d > c ? Values(2,1,3,4) : Values(2,1,4,3)
                else
                    d > b ? Values(3,1,4,2) : Values(3,2,4,1)
                end
            end
        end
    else
        if a > c
            if d > a
                d > b ? Values(2,3,1,4) : Values(2,4,1,3)
            else
                d > c ? Values(3,4,1,2) : Values(3,4,2,1)
            end
        else
            if b > c
                if d > c
                    d > b ? Values(1,3,2,4) : Values(1,4,2,3)
                else
                    d > a ? Values(1,4,3,2) : Values(2,4,3,1)
                end
            else
                if d > b
                    d > c ? Values(1,2,3,4) : Values(1,2,4,3)
                else
                    d > a ? Values(1,3,4,2) : Values(2,3,4,1)
                end
            end
        end
    end
end

function triangleinteger(r,c)
    Int(r*(r-1)/2)+c
end
function triangleintegers(R,e1=true,e2=true,e3=true)
    for r ∈ 1:R
        for c ∈ 1:r
            print(triangleinteger(e1 ? r : R-r+c,e2 ? c : r-c+1),",")
        end
        print("\n")
    end
end
function trianglecoords(R,e1=true,e2=true,e3=true)
    for r ∈ 1:R
        for c ∈ 1:r
            print((e1 ? r : R-r+c,e2 ? c : r-c+1),",")
        end
        print("\n")
    end
end=#

