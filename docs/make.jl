using Documenter, SymmetricTermSparsity

DocMeta.setdocmeta!(
    SymmetricTermSparsity, :DocTestSetup, :(using SymmetricTermSparsity); recursive=true,
)
makedocs(;
    modules=[SymmetricTermSparsity],
    authors="Johannes Schmucker and Daniel Brosch",
    sitename="SymmetricTermSparsity.jl",
    format=Documenter.HTML(;
        edit_link="main",
        canonical="https://www.danielbrosch.com/SymmetricTermSparsity.jl/",
    ),
    pages=["Manual" => "index.md"],
)
