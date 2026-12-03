# Build the documentation locally with
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'
#   julia --project=docs docs/make.jl
#
# and open docs/build/index.html. On GitHub, .github/workflows/Documentation.yml builds and
# deploys it to the gh-pages branch on every push to main and every tag.
using Documenter
using simQNT

makedocs(
    sitename = "simQNT.jl",
    authors = "Noah Plant",
    modules = [simQNT],
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        canonical = "https://noah-1019.github.io/simQNT.jl",
        edit_link = "main",
    ),
    pages = [
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
        "The probe model" => "model.md",
        "API reference" => "api.md",
        "Reproducing the paper" => "reproducing.md",
        "How AI was used" => "ai_use.md",
    ],
    checkdocs = :exports,
)

deploydocs(
    repo = "github.com/noah-1019/simQNT.jl.git",
    devbranch = "main",
)
