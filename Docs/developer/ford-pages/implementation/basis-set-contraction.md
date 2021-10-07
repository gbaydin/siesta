title: Basis Set Contractions

## General Idea

The basis set contraction follows the original proposal of Ozaki,
in which calculations are performed using a contracted basis set
{\( \phi \)} starting from a primitive set {\( \chi \)}:

$$ \left | \phi_{i} \right > = \sum_{q} a_{qi} \left | \chi_{q} \right > $$

In their original implementation, only functions with same (l,m)
quantum numbers are contracted. The coefficients a_{qi} are optimized
for a given geometry; however, this optimization is performed
only at the first step of a molecular dynamics simulation, and coefficients
remain unchanged during the rest of the simulation.

In the current SIESTA implementation, instead, we have that *all* of the
primitive basis orbitals can participate in a given contracted orbital,
allowing us to drastically reduce the number of contracted orbitals, at the
cost of losing the (l,m) characteristics for said orbitals. To show a practical
example, one could take a Carbon atom with a DZP primitive basis set. This
primitive set has 13 functions: 2 s, 6 p, and 5 d for polarization. In Ozaki's
original scheme, this would be reduced to 9 functions: 1 s, 3 p, 5 d.
Meanwhile, SIESTA's current implementation allows us to reduce this even
further to the minimal basis set: just 4 contracted orbitals. This greatly
reduces the cost of Hamiltonian diagonalization, although mitigated by the
fact that we need *a lot* more SCF steps to properly optimize the contraction
coefficients.

Another difference with the original implementation is that we allow the
re-optimization of contraction coefficients every Nth molecular dynamics step,
thus providing a better description overall.

## Execution flowchart
One could think of a regular *ab initio* molecular dynamics scheme as two
nested loops: the outer one moves the atom following Newton's laws, while
the inner loop converges the wavefunction or electron density in order to
get energies and forces.

In the contraction scheme, a third loop is nested between those mentioned
above: one that, according to electronic properties, optimizes the contraction
coefficients for a given atomic structure.



The optimization of contraction coefficients is performed via either
Conjugate Gradients or L-BFGS, using the following gradients:

$$ \frac{ \partial E }{ \partial a_{iq} } = 2 * \sum_{j}
   \Rho_{ij} \left < \chi_{q} | \hat{H} | \phi_{j} \right >
 - E_{ij}    \left < \chi_{q} |    S    | \phi_{j} \right > $$

Where S is the overlap matrix, H is the Hamiltonian, \( \Rho \) is the
density matrix and E is the energy-weighted density matrix. All of these
matrices need to come from a converged SCF calculation.

## The initial guess
As with any optimization scheme, we need a starting guess for the
contraction coefficients. A tempting choice are (part) of the
hamiltonian eigenvectors for a calculation in the primitive space;
however, obtaining these from SIESTA is, at least, difficult. Since
we only need a starting guess, we will settle for something similar
to those coefficients: a decomposition of the density matrix.

Suppose we perform an SCF calculation in the entire primitive space.
We now take a square segment of the density and overlap matrices,
containing only the elements belonging to a given atom's orbitals.
Using the overlap matrix to convert the density matrix into the
orthogonal basis space, we then decompose this section of the
density matrix via either Eigenvalue decomposition or RRQR
decomposition. We then use the overlap matrix again to convert
the eigenvectors obtained into the atomic basis space. Finally
we sort these eigenvectors according to their eigenvalues (in
RRQR they are already sorted in a similar fashion), and keep the
first N eigenvectors, with N being the amount of contracted
orbitals we want for a given atom. Each of these eigenvectors
is now the set of coefficients \(a_{iq}\) we will use for contracted
orbital i.

The fact that we are using only a fraction of the density and overlap
matrices is not really bothersome since we only need these coefficients
as an initial guess; we won't be extracting any sort of physical information
from them. What's more, we can make an additional approximation: since
we are starting from a full-primitive SCF calculation, we can just
split our whole system in M regions, each containing a smaller number of
atoms than the full system, and use the density and overlap matrices for
each of these regions, thus greatly reducing the cost of the calculation.

And, in a final tweak, we don't really care about the density matrix being
fully converged. Therefore, we just perform 5 SCF steps for each region
and end those calculations without achieving any sort of convergence.

## Relevant data structures
Since we are now dealing with two "basis set spaces", some of the regular
SIESTA data structures need to have their respective "primitive" version.
The already existing arrays and matrices will always refer to the "contracted"
space. This is in addition to the contraction coefficients themselves,
which also need some form of storage.

Starting from this last sentence, we find first the contraction coefficient
structure in contract_basis_c module (c stands for core). The outer part of
this structure is an array of length equal to the number of atoms in the
unit cell. Each of this atoms has a 2D array containing every possible
(contracted, primitive) pair for said atom, with each of the array's elements
being either the coefficient \( a_{iq} \) or the magnitude \( dE / da_{iq} \).
For example, atom_contractions(2)%coeffs(4,13)%a is the value of \( a_{iq} \)
for contracted orbital n°4 and primitive orbital n°13, belonging to atom n°2.
Analogously, atom_contractions(3)%coeffs(1,8)%dEda contains the value of
\( dE / da_{iq} \) for contracted orbital n°1 and primitive n°8 in atom n°4.

The module contract_basis, instead, contains the relevant arrays that need
to be kept separate from their regular (contracted) versions. These include
the Overlap, Hkin and Hvkb matrices, the total Hamiltonian, and their sparsity
pattern in the primitive space (represented both in an object and in arrays
numMp, listMp, and listMptrp). Primitive sparsity pattern and matrices start
with the prefix "prim_".

In addition, small modifications were added in other parts of existing
SIESTA structures: atom types now include the number of contracted orbitals,
while atomlists now have the arrays iaprim, iprimit, lastpr and indxupr which
perform the same functions as iaorb, iphorb, lasto and indxuo. Also the
variables nopr_s, nopr_u and nopr_l are analogous to no_u, no_s and no_l,
indicating the number of primitives in a) the supercell, b) the unit cell or
c) the current node.