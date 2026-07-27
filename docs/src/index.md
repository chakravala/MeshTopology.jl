# MeshTopology.jl

*Immersed grids, quotient topology, or (discontinuous) Lagrange simplices*

[![Build status](https://ci.appveyor.com/api/projects/status/g3x79w03ytao0tqs?svg=true)](https://ci.appveyor.com/project/chakravala/meshtopology-jl)
[![PDF 2021](https://img.shields.io/badge/PDF-2021-blue.svg)](https://www.dropbox.com/sh/tphh6anw0qwija4/AAACiaXig5djrLVAKLPFmGV-a/Geometric-Algebra?preview=differential-geometric-algebra-2021.pdf)
[![PDF 2025](https://img.shields.io/badge/PDF-2025-blue.svg)](https://www.dropbox.com/sh/tphh6anw0qwija4/AAACiaXig5djrLVAKLPFmGV-a/Geometric-Algebra?preview=grassmann-cartan-2025.pdf)
[![Hardcover 2025](https://img.shields.io/badge/Hardcover-2025-blue.svg)](https://www.lulu.com/shop/michael-reed/principal-differential-geometric-algebra/hardcover/product-kv6n8j8.html)
[![Paperback 2025](https://img.shields.io/badge/Paperback-2025-blue.svg)](https://www.lulu.com/shop/michael-reed/principal-differential-geometric-algebra/paperback/product-yvk7zqr.html)

*MeshTopology.jl* introduces a foundational unified topological framework for various types of computational meshes, purpose-built for the formulation of manifolds with non-trivial topological structure.
Written in Julia, [MeshTopology.jl](https://github.com/chakravala/MeshTopology.jl) unifies grids, quotient topology, and Lagrange simplex finite elements with support for fiber product topology; enabling directly executable generalized treatment of geometric PDEs over grids, meshes, and simplicial decompositions.

```
                   _    _____                  _
   /\/\   ___  ___| |__/__   \___  _ __   ___ | | ___   __ _ _   _
  /    \ / _ \/ __| '_ \ / /\/ _ \| '_ \ / _ \| |/ _ \ / _` | | | |
 / /\/\ \  __/\__ \ | | / / | (_) | |_) | (_) | | (_) | (_| | |_| |
 \/    \/\___||___/_| |_\/   \___/| .__/ \___/|_|\___/ \__, |\__, |
                                  |_|                  |___/ |___/
```
developed by [chakravala](https://github.com/chakravala) for [Cartan.jl](https://github.com/chakravala/Cartan.jl)

Provides general `ImmersedTopology` specifications.
Many of these modular methods can work on input meshes or product topologies of any dimension, although there are some methods which are specialized.

**Definition**. Commonly used fundamental building blocks are
* `ImmersedTopology{N,M} = AbstractArray{Values{N,Int},M}`
    * `ProductTopology` generates basic product topologies for grids
    * `SimplexTopology` defines continuous simplex immersion
    * `DiscontinuousTopology` disconnects for discontinuous
    * `LagrangeTopology` extends for Lagrange polynomial base
    * `QuotientTopology` defines classes of quotient identification

Generalizing upon `ProductTopology`, the `QuotientTopology` defines a quotient identification across the boundary fluxes of the region,
which then enables different specializations of `QuotientTopology` as

* `OpenTopology`: all boundaries don't have accumulation points,
* `CompactTopology`: all points have a neighborhood topology,
* `CylinderTopology`: closed ribbon with two edge open endings,
* `MobiusTopology`: twisted ribbon with one edge open ending,
* `WingTopology`: upper and lower surface topology of wing,
* `MirrorTopology`: reflection boundary along mirror (basis) axis,
* `ClampedTopology`: each boundary face is reflected to be compact,
* `TorusTopology`: generalized compact torus up to 5 dimensions,
* `HopfTopology`: compact topology of the Hopf fibration in 3D,
* `KleinTopology`: compact topology of the Klein bottle domain,
* `PolarTopology`: polar compactification with open edge boundary,
* `SphereTopology`: generalized mathematical sphere, compactified,
* `GeographicTopology`: axis swapped from `SphereTopology` in 2D.

Combination of `PointArray <: Coordinates` and `ImmersedTopology` leads into definition of `TensorField` as a global section of a `FrameBundle`.

Utility methods for `QuotientTopology` include `isopen` and `iscompact`, while utility methods for `SimplexTopology` include `nodes`, `sdims`, `subelements`, `subimmersion`, `topology`, `totalelements`, `totalnodes`, `vertices`, `elements`, `isfull`, `istotal`, `iscover`, `isdiscontinuous`, `isdisconnected`, `continuous`, `disconnect`, `getfacet`, `getimage`, `edges`, `facets`, `complement`, `interior`, `∂`, `degrees`, `weights`, `adjacency`, `antiadjacency`, `incidence`, `laplacian`, `neighbors`.

Many of these methods can automatically generalize to higher dimensional manifolds and are compatible with discrete differential geometry.

```@contents
Pages = ["library.md"]
```

* Michael Reed, [Foundations of differential geometric algebra](https://vixra.org/abs/2304.0228) (2021)
* Michael Reed, [Differential geometric algebra: compute using Grassmann.jl and Cartan.jl](https://www.dropbox.com/sh/tphh6anw0qwija4/AAACiaXig5djrLVAKLPFmGV-a/Geometric-Algebra?preview=grassmann-cartan-2025.pdf) (2025)
* Michael Reed, [Principal Differential Geometric Algebra: compute using Grassmann.jl, Cartan.jl](https://www.lulu.com/shop/michael-reed/principal-differential-geometric-algebra/hardcover/product-kv6n8j8.html) (Hardcover, 2025)
* Michael Reed, [Principal Differential Geometric Algebra: compute using Grassmann.jl, Cartan.jl](https://www.lulu.com/shop/michael-reed/principal-differential-geometric-algebra/paperback/product-yvk7zqr.html) (Paperback, 2025)

Please consider donating to show your thanks and appreciation to this project at [liberapay](https://liberapay.com/chakravala), [GitHub Sponsors](https://github.com/sponsors/chakravala), [Patreon](https://patreon.com/dreamscatter), [Lulu](https://lulu.com/spotlight/chakravala) or [contribute](https://github.com/chakravala/Grassmann.jl/graphs/contributors) (documentation, tests, examples) in the repositories.
