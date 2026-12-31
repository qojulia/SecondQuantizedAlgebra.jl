using Literate

length(ARGS) == 2 || error("usage: julia run_literate_example.jl INPUT.jl OUTPUT_DIR")

input_file = abspath(ARGS[1])
output_dir = abspath(ARGS[2])
repo_root = normpath(joinpath(@__DIR__, ".."))

extra_literate_config = if isempty(get(ENV, "CI", ""))
    Dict("repo_root_path" => repo_root, "repo_root_url" => "file://" * repo_root)
else
    Dict()
end

function postprocess(content)
    return replace(content, r"(?m)^[^\n]*#\s*hide[ \t]*(?:\n|$)" => "")
end

function preprocess(content)
    occursin(r"(?m)^using .*Plots", content) || return content
    return """
    using Plots #hide
    gr() #hide
    default(fontfamily = \"Computer Modern\") #hide
    nothing #hide

    $content
    """
end

Literate.markdown(
    input_file,
    output_dir;
    flavor = Literate.DefaultFlavor(),
    config = extra_literate_config,
    execute = true,
    preprocess = preprocess,
    postprocess = postprocess,
)
