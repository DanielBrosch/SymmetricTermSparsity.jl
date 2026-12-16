using Documenter, SymmetricTermSparsity

DocMeta.setdocmeta!(
    SymmetricTermSparsity, :DocTestSetup, :(using SymmetricTermSparsity); recursive=true,
)
makedocs(;
    modules=[SymmetricTermSparsity],
    authors="Johannes Schmucker and Daniel Brosch",
    sitename="SymmetricTermSparsity.jl",
    remotes=nothing,
    format=Documenter.HTML(;
        edit_link=nothing, repolink="https://github.com/DanielBrosch/SymmetricTermSparsity.jl",
    ),
    pages=["Manual" => "index.md"],
)

if get(ENV, "GITHUB_ACTIONS", "false") == "true"
    deploydocs(; repo="github.com/DanielBrosch/SymmetricTermSparsity.jl", devbranch="main")
end
