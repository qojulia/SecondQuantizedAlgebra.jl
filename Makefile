JULIA:=julia
# Run four isolated Literate workers by default; override this on smaller machines.
DOCUMENTER_LITERATE_WORKERS ?= 4

default: help

setup:
	${JULIA} -e 'import Pkg; Pkg.add(["Changelog", "LiveServer"])'
	${JULIA} -e 'using Pkg; Pkg.Apps.add("Runic")'

format: ## Format all Julia files with Runic
	runic --inplace src/ ext/ lib/ test/ benchmark/ examples/ docs/

servedocs:
	${JULIA} --project=docs -e 'using Pkg; Pkg.develop([PackageSpec(path="lib/ExactCoefficients"), PackageSpec(path=pwd())]); Pkg.instantiate()'
	DOCUMENTER_LITERATE_WORKERS=${DOCUMENTER_LITERATE_WORKERS} ${JULIA} --project=docs docs/make_md_examples.jl
	${JULIA} --project=docs -e 'using LiveServer; LiveServer.servedocs(skip_files=[joinpath("docs", "src", "changelog.md")])'

test:
	${JULIA} --project -e 'using Pkg; Pkg.develop(PackageSpec(path="lib/ExactCoefficients")); Pkg.resolve(); Pkg.test()'

test-exact:
	${JULIA} --project=lib/ExactCoefficients/test -e 'using Pkg; Pkg.develop(PackageSpec(path="lib/ExactCoefficients")); Pkg.instantiate()'
	${JULIA} --project=lib/ExactCoefficients/test lib/ExactCoefficients/test/runtests.jl

jet:
	${JULIA} --project=test -e 'using Pkg; Pkg.develop([PackageSpec(path="lib/ExactCoefficients"), PackageSpec(path=pwd())]); Pkg.instantiate()'
	${JULIA} --project=test test/quality/JET.jl

docs:
	${JULIA} --project=docs -e 'using Pkg; Pkg.develop([PackageSpec(path="lib/ExactCoefficients"), PackageSpec(path=pwd())]); Pkg.instantiate()'
	DOCUMENTER_LITERATE_WORKERS=${DOCUMENTER_LITERATE_WORKERS} ${JULIA} --project=docs docs/make.jl

docs-exact:
	${JULIA} --project=lib/ExactCoefficients/docs -e 'using Pkg; Pkg.develop(PackageSpec(path="lib/ExactCoefficients")); Pkg.instantiate()'
	DOCUMENTER_LITERATE_WORKERS=${DOCUMENTER_LITERATE_WORKERS} ${JULIA} --project=lib/ExactCoefficients/docs lib/ExactCoefficients/docs/make.jl

servedocs-exact:
	${JULIA} --project=lib/ExactCoefficients/docs -e 'using Pkg; Pkg.develop(PackageSpec(path="lib/ExactCoefficients")); Pkg.instantiate()'
	DOCUMENTER_LITERATE_WORKERS=${DOCUMENTER_LITERATE_WORKERS} ${JULIA} --project=lib/ExactCoefficients/docs lib/ExactCoefficients/docs/make_md_examples.jl
	${JULIA} --project=lib/ExactCoefficients/docs -e 'using LiveServer; LiveServer.servedocs(; foldername="lib/ExactCoefficients/docs")'

bench:
	${JULIA} --project=benchmark -e 'using Pkg; Pkg.develop([PackageSpec(path="lib/ExactCoefficients"), PackageSpec(path=pwd())]); Pkg.instantiate()'
	${JULIA} --project=benchmark benchmark/runbenchmarks.jl

benchlocal: ## Run benchmarks, save to data/, and print changelog
	${JULIA} --project=benchmark -e 'using Pkg; Pkg.develop([PackageSpec(path="lib/ExactCoefficients"), PackageSpec(path=pwd())]); Pkg.instantiate()'
	${JULIA} --project=benchmark benchmark/runbenchmarks_local.jl

changelog: ## Format Changelog.md with Changelog.jl
	${JULIA} -e 'using Changelog; Changelog.generate(Changelog.CommonMark(), "Changelog.md"; repo = "qojulia/SecondQuantizedAlgebra.jl")'

all: setup format test docs

help:
	@echo "The following make commands are available:"
	@echo " - make setup: install the dependencies for make command"
	@echo " - make format: format codes with JuliaFormatter"
	@echo " - make test: run the tests"
	@echo " - make test-exact: run ExactCoefficients standalone tests"
	@echo " - make jet: run JET static analysis"
	@echo " - make docs: instantiate and build the documentation"
	@echo " - make docs-exact: instantiate and build ExactCoefficients documentation"
	@echo " - make servedocs: serve the documentation locally"
	@echo " - make servedocs-exact: serve ExactCoefficients documentation locally"
	@echo " - make bench: run the benchmarks"
	@echo " - make benchlocal: run benchmarks, save results, and print changelog"
	@echo " - make changelog: format Changelog.md with Changelog.jl"
	@echo " - make all: run every commands in the above order"

.PHONY: default setup format test test-exact jet docs docs-exact servedocs servedocs-exact bench benchlocal changelog all help
