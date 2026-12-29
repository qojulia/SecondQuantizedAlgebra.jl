# # Exact Finite-N Tavis–Cummings Model in the Symmetric Subspace
#
# In the Tavis–Cummings model, a cavity photon can excite any of ``N``
# identical two-level atoms with the same coupling strength. The Hamiltonian
#
# ```math
# H = \omega_c a^\dagger a + \omega_a S^{ee}
#   + g (a^\dagger S^{ge} + a S^{eg})
# ```
#
# is invariant under permutations of the atoms. If the atoms start in a
# symmetric state, they remain in the symmetric subspace. One state for
# each excitation count from zero to ``N`` then suffices.
#
# ## Collective operators
#
# Each `CollectiveTransition` sums a single-atom transition over all
# atoms. The diagonal operators count atoms in the two levels.

using SecondQuantizedAlgebra
using QuantumOpticsBase

hc = FockSpace(:cavity)
ha = CollectiveNLevelSpace(:atoms, (:g, :e))
h = hc ⊗ ha

@qnumbers a::Destroy(h, 1)
Sge = CollectiveTransition(h, :S, :g, :e, 2)
Seg = Sge'
See = CollectiveTransition(h, :S, :e, :e, 2)
Sgg = CollectiveTransition(h, :S, :g, :g, 2)

@variables ωc ωa g
H = ωc * a' * a + ωa * See + g * (a' * Sge + a * Seg)

# Operators on different atoms commute, so only terms acting on the
# same atom contribute to ``[S^{ge}, S^{eg}] = S^{gg} - S^{ee}``.

iszero(simplify(commutator(Sge, Seg) - Sgg + See))

# Each interaction term exchanges one photon for one atomic excitation
# or vice versa. The total excitation number is conserved.

iszero(simplify(commutator(H, a' * a + See)))

# ## Symmetric basis
#
# Fix the total occupation of the two atomic levels to ``N = 20``.
# Enumerating the possible occupation pairs gives ``N+1`` symmetric
# states out of the ``2^N`` states of distinguishable atoms.

N = 20
b1 = NLevelBasis(2)
ba = ManyBodyBasis(b1, bosonstates(b1, N))
length(ba), 2^N

# ## Numerical Hamiltonian
#
# Keep up to 12 cavity photons and set the atom and cavity on resonance.
# Each of the 13 photon states pairs with 21 atomic states, so the sparse
# Hamiltonian acts on a space of dimension 273.

nphotons = 12
bc = FockBasis(nphotons)
b = bc ⊗ ba
Hnum = to_numeric(H, b; parameter = Dict(ωc => 1.0, ωa => 1.0, g => 0.1))
size(Hnum.data)

# The two populations sum to the atom number on every basis state,
# giving ``S^{gg} + S^{ee} = N`` times the identity.

number_identity = to_numeric(Sgg + See, b)
number_identity ≈ N * one(b)
