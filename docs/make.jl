using Documenter, Grassmann, Cartan

makedocs(
    # options
    modules = [MeshTopology],
    doctest = false,
    format = Documenter.HTML(prettyurls = true), #get(ENV, "CI", nothing) == "true"),
    remotes = nothing,
    sitename = "MeshTopology.jl",
    authors = "Michael Reed",
    pages = Any[
        "Home" => "index.md",
        "Library" => "library.md",
        "AGPL-3.0" => "agpl.md"
        ]
)

deploydocs(
    repo   = "github.com/chakravala/MeshTopology.jl.git",
    target = "build",
    deps = nothing,
    make = nothing
)

# make multiline HTML
# find build -name "*.html" -exec tidy -m -i -q {} \;
