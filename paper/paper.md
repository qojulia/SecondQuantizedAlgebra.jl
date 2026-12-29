---
title: 'SecondQuantizedAlgebra.jl: Reusable symbolic operator algebra for quantum optics and many-body physics'
tags:
  - Julia
  - quantum optics
  - symbolic computation
  - many-body physics
  - open quantum systems
authors:
  - name: Orjan Ameye
    orcid: 0000-0001-7082-7300
    affiliation: 1
  - name: Christoph Hotter
    orcid: 0009-0003-3854-0264
    affiliation: 2
  - name: David Plankensteiner
    orcid: 0009-0007-2415-4230
    affiliation: 3
affiliations:
  - name: Department of Physics, University of Konstanz, Germany
    index: 1
  - name: Department of Physics, Massachusetts Institute of Technology, Cambridge, Massachusetts, USA
    index: 2
  - name: Institut für Theoretische Physik, Universität Innsbruck, Technikerstr. 21a, A-6020 Innsbruck, Austria
    index: 3
date: 7 December 2026
bibliography: paper.bib
---

# Summary

<!-- Summary: A description of the high-level functionality and purpose of the software for a diverse, non-specialist audience. -->

Quantum optics and many-body theory rely on noncommuting operators. Performing calculations with them requires repeated reordering and simplification. As modes, atomic levels, interactions, and perturbative orders grow, intermediate expressions quickly outgrow manual calculation. SecondQuantizedAlgebra.jl is a Julia package [@Bezanson2017] automating symbolic operator algebra across composite Hilbert spaces and indexed ensembles. It supports bosonic, spin, Pauli, finite-level, collective-transition, and position-momentum operators. Researchers can build conservative and dissipative models, evaluate commutators, manipulate collective sums, transform operators, and convert expressions directly to numerical operators. These capabilities provide a shared foundation for research software, connecting analytic derivations and numerical simulations through a common model definition.

# Statement of need

<!-- Statement of need: A section that clearly illustrates the research purpose of the software and places it in the context of related work. This should clearly state what problems the software is designed to solve, who the target audience is, and its relation to other work. -->

Theoretical research in quantum optics and many-body physics often proceeds from an analytical derivation to numerical evaluation. Perturbative methods such as Feshbach projection [@Reiter2012; @Chruscinski2013], Schrieffer-Wolff transformations [@ArayaDay2025; @Diotallevi2024], and high-frequency expansions [@Eckardt2015; @Seibold2025] produce large operator products and nested commutators whose terms grow rapidly with order. Similarly, cumulant expansions [@Kubo1962] derive coupled equations of motion for operator expectation values and close the hierarchy by neglecting higher-order cumulants, often across symbolically indexed sums of $N$ atoms or modes. Efficient symbolic operator algebra is therefore essential for extending calculations beyond low-order approximations.

Before simulating a model numerically, it is often useful to first work on it analytically. A direct numerical simulation has to be repeated for every set of parameter values, whereas an analytical result keeps the parameters symbolic and can be reused for all of them. In addition, symbolic expressions also show which processes contribute and how they depend on the parameters, which builds intuition for the physics. Nevertheless, in most cases the final expressions still need to be evaluated numerically. SecondQuantizedAlgebra.jl automates the error-prone manual conversion by turning symbolic Hamiltonians and dissipative generators into numerical operators for QuantumOptics.jl [@Kraemer2018] and QuantumToolbox.jl [@QuantumToolbox]. 

SecondQuantizedAlgebra.jl serves both as a standalone engine and as a common representation of quantum models for research packages. To date, it underpins cumulant expansions in QuantumCumulants.jl [@Plankensteiner2022], quantum input-output modeling [@Hotter2026QIO], and high-frequency expansions [@FloquetExpansions]. It targets both physicists who want a symbolic representation to define their systems, perform complex operator calculations, and developers building specialized tools that connect analytic models to numerical simulation.

# State of the field

<!-- State of the field: A description of how this software compares to other commonly-used packages in the research area. If related tools exist, provide a clear “build vs. contribute” justification explaining your unique scholarly contribution and why existing alternatives are insufficient. -->

Several tools support symbolic calculations with quantum operators. SNEG provides second-quantized operator algebra in Mathematica [@Zitko2011], while SymPy [@Meurer2017] and OpenFermion [@McClean2020] provide related functionality in Python. These tools address overlapping needs in analytical quantum physics. Our target workflow combines interactive model development with repeated operator calculations in higher-order perturbative expansions and subsequent numerical simulation. Julia provides an interactive programming environment with compiled execution and an established ecosystem for scientific computing, making it a suitable setting for connecting these stages.

Within Julia, QuantumAlgebra.jl [@QuantumAlgebra] provides closely related capabilities, including normal ordering, indexed operator sums, expectation values, and numerical code generation. SecondQuantizedAlgebra.jl emphasizes performance and interoperability through the operator and expectation representations used by QuantumCumulants.jl, its ModelingToolkit-based equation workflow [@Ma2021; @Gowda2021], and direct conversion to QuantumOptics.jl and QuantumToolbox.jl operators. QuantumSymbolics.jl [@QuantumSymbolics] likewise emphasizes interoperability, providing symbolic states, operators, and channels with translation to several numerical representations. However, its general expression and rewriting framework differs from SecondQuantizedAlgebra.jl's eagerly canonicalized operator arithmetic, focusing on representation of quantum information, computing, and networking protocols and operations.

SecondQuantizedAlgebra.jl was separated from QuantumCumulants.jl to make this specialized algebra available independently of cumulant expansions, replacing its original symbolic engine with a complete from-scratch rewrite. It preserves the user-facing modeling conventions of its predecessor so existing models carry over with few changes, while rebuilding the underlying operator representation, algebraic core, and numerical conversion for performance and extensibility. In addition, we provide a plethora of additional features, including constrained indexed sums, open quantum system representations, unitary transformations and non-polynomial expressions. Reproducible benchmarks in `benchmark/comparison/` characterize its performance relative to alternative tools for specific workloads.

# Software design

<!-- Software design: An explanation of the trade-offs you weighed, the design/architecture you chose, and why it matters for your research application. This should demonstrate meaningful design thinking beyond a superficial code structure description. -->

A key performance challenge is controlling intermediate expression growth during repeated products and commutators. Operators act on subsystems $\mathcal{H}_m$ of a composite Hilbert space $\mathcal{H} = \mathcal{H}_1 \otimes \dots \otimes \mathcal{H}_M$, where factors on distinct subsystems commute unless both have odd fermionic parity. SecondQuantizedAlgebra.jl keeps polynomial operator expressions in a canonical form: a sum of distinct terms, where each term is an ordered product of operators. Within a product, factors are sorted by Hilbert-space index $m$, so that those acting on the same $\mathcal{H}_m$ are adjacent. Each such group follows a fixed local ordering (for example normal ordering for bosonic operators) and is simplified using the local identities of its subsystem. Applying those rules again leaves the expression unchanged, which stops the simplification. Each arithmetic operation reduces its result to this form as it is constructed, combining equal terms and exposing cancellations before later operations act on them. This can limit intermediate growth when calculations produce many cancelling terms. The trade-off is that products are expanded and ordered even when a later calculation would discard them.
<!-- Identities that can greatly multiply the number of terms, such as completeness expansion of ground-state projectors, therefore remain explicit. -->

Reducing expressions as they are built means repeatedly traversing and rewriting products that can contain several kinds of operators. To keep this work type-stable, SecondQuantizedAlgebra.jl represents all elementary operators within an expression with the same concrete Julia type, `Op`. This type is parameterized by the set of admissible operator algebras, allowing Julia to specialize the algebraic operations at compile time. New operator algebras can define their own local rules through Julia's multiple dispatch. The general code for sums and products stays unchanged. The operator fields use fixed-width 32-bit integers to encode interned names, the Hilbert-space index $m$, and level or site indices, making each `Op` an immutable, fixed-size value. A product can therefore store all its factors inline in a contiguous array, without allocating a separate object for each factor. The same fields provide a direct basis for comparing and hashing operators.

Once a product has been reduced, its canonical representation lets the algebra identify contributions to the same term. Every polynomial operator expression is stored in a single type, `QAdd`, a sum of terms in which each term is an ordered operator product with a scalar coefficient. It holds these terms in a hash table that maps canonical operator products to scalar coefficients. Each key caches its hash, so multiplication can send each reduced contribution directly to the table, update the matching coefficient, and remove the entry if that coefficient becomes zero. Collecting terms during multiplication avoids building a separate list of expanded terms for later simplification. The table has concrete key and coefficient types, and polynomial arithmetic is type-stable across cancellations: it returns a `QAdd` whether the result contains many terms, a single term, or none.

Eager canonicalization also requires canonical scalar coefficients so cancelling terms vanish immediately. General-purpose symbolic expressions in Symbolics.jl [@Gowda2021] can require a separate simplification step to recognize exact cancellations involving complex numbers or radicals. We therefore make coefficients canonical by construction in `CNum`. Exact numbers are stored as complex rationals of any size, with radicals reduced to products of prime roots, and parameter dependence as ordered sums of monomials. Sums and products in this representation are already canonical, so no separate rewriting pass is needed. All other coefficients remain general Symbolics.jl expressions. Any scalar expression is thus admissible, although exact cancellation is guaranteed only for the classes above. The price is a scalar arithmetic of our own and a translation layer between the two representations, which must follow changes in Symbolics.jl. We maintain this layer deliberately so users can define parameters as Symbolics.jl variables without slowing the core.

To keep the package lightweight and reusable across ecosystems, the algebraic core has no hard dependency on any numerical solver. A backend-neutral conversion layer constructs sparse matrices, while Julia package extensions translate them into the native operator types of QuantumOpticsBase.jl and QuantumToolbox.jl. New numerical backends can be added without modifying the algebra, while symbolic expectation values exit directly to Symbolics.jl and ModelingToolkit for equation-of-motion packages.

# Research impact statement

<!-- Research impact statement: Evidence of realized impact (publications, external use, integrations) or credible near-term significance (benchmarks, reproducible materials, community-readiness signals). The evidence should be compelling and specific, not aspirational. -->

SecondQuantizedAlgebra.jl has been used in research since its extraction from QuantumCumulants.jl [@Plankensteiner2022] in June 2025, both directly and through downstream packages. QuantumInputOutput.jl builds symbolic models of quantum pulses in the input-output network (SLH) formalism on our algebra [@Hotter2026QIO]. A study of swing-up of quantum emitter population (SUPER) excitation in quantum dots combines both packages [@Kerber2026]. QuantumCumulants.jl computes its operator algebra with our package. Through QuantumCumulants.jl, fourth-order cumulant equations for superradiant photon bunching in nanolasers have been derived [@BundgaardNielsen2026], and @Hotter2026 established a photon-correlation non-Gaussianity criterion.

Before the separation, the predecessor algebra supported broad research inside QuantumCumulants.jl. Many of these studies derive mean-field and cumulant equations for collective light-matter systems, such as superradiant lasers, solid-state masers, and multilevel atoms in a cavity [@Hernandez2024]. Several carry the expansion to fourth and fifth order, either to test its validity [@FowlerWright2023] or to resolve nonreciprocal synchronization of quantum spins [@Nadolny2025a]. Others use the derived equations to verify hand-optimized implementations for superradiant atomic arrays [@RubiesBigorda2023] or as a reference for different approximations, e.g., the discrete truncated Wigner approximation [@DTWA2023]. Others extended the codebase directly, such as modeling conditional heterodyne dynamics of superradiant lasing [@Yu2024] or building systematic time coarse-graining of driven systems in QuantumGraining.jl [@Bello2025]. With a faster, standalone symbolic engine, SecondQuantizedAlgebra.jl makes higher-order accuracy, more complex models, and new analytical methods practical on top of the same operator algebra.

# AI usage disclosure

Generative AI tools assisted the development of the software, its documentation, and this manuscript. We used Anthropic's Claude models through Claude Code and OpenAI's GPT models through Codex for code suggestions, refactoring, test and benchmark scripts, documentation drafts, and language editing. All assisted output was reviewed, tested, and revised by the authors. The design decisions and scientific claims are our own, and we take full responsibility for the content.

# Acknowledgements

This research was funded in whole or in part by the Austrian Science Fund (FWF) 10.55776/J4865. For the purpose of open access, the author has applied a CC BY public copyright license to any Author Accepted Manuscript (AAM) version arising from this submission.

# References
