title: Basis Set Contractions

## General Idea
The basis set contraction follows the original proposal of
[Ozaki](https://dx.doi.org/10.1103/PhysRevB.67.155108), in which calculations
are performed using a contracted basis set { \( \phi \) } starting from a
primitive set { \( \chi \) }:

$$ \left | \phi_{i} \right > = \sum_{q} a_{qi} \left | \chi_{q} \right > $$

In their original implementation, only functions with same (*l*, *m*) quantum
numbers are contracted. The coefficients \(a_{qi}\) are optimized for a given
geometry; however, this optimization is performed only at the first step of a
molecular dynamics simulation, and thus the coefficients remain unchanged during
the rest of the simulation.

In the current SIESTA implementation, instead, we have that *all* of the
primitive basis orbitals belonging to a given atom can participate in a 
contracted orbital belonging to that same atom, allowing us to drastically
reduce the number of contracted orbitals, at the cost of losing the (*l*, *m*)
dependent characteristics for said orbitals. To show a practical example, one
could take a Carbon atom with a DZP primitive basis set. This primitive set has
13 functions: 2 s, 6 p, and 5 d for polarization. In Ozaki's original scheme,
those 13 functions would be reduced to 9 (1 s, 3 p, 5 d), while SIESTA's current
implementation allows us to reduce this even further to the minimal basis set:
just 4 contracted orbitals. This greatly reduces the cost of Hamiltonian
diagonalization, although it is a bit mitigated by the fact that we need *a lot*
more SCF steps to properly optimize the contraction coefficients.

Another difference with the original implementation is that here we allow the
re-optimization of contraction coefficients every Nth molecular dynamics step,
thus providing a better description overall. Contributions of this re-adjustment
to forces and stress are assumed to be negligible and thus not considered;
see section **II**-**C** of
[this work](https://dx.doi.org/10.1103/PhysRevB.80.205104) for a dicussion
regarding forces on a similar scheme.

In the following lines, the user-defined basis set will be called the
*primitive* basis set, with operations happening in *primitive space*, whereas
the minimal basis set will be called the *contracted* basis set, with 
operations belonging to the *contracted space*. Most of the regular SIESTA
codebase (e.g. TranSIESTA) is left untouched and works on the contracted
basis space.

## Execution flowchart
One could think of a regular *ab initio* Born-Oppenheimer molecular dynamics
scheme as two nested loops: the outer one moves the atoms following Newton's
laws of motion, while the inner loop converges the wavefunction or electron
density in order to get energies and forces.

In the contraction scheme implemented here, a third loop is nested between those
mentioned above: one that, according to electronic properties, optimizes the
contraction coefficients for a given atomic structure.



The optimization of contraction coefficients is performed via either
Conjugate Gradients or L-BFGS, using the following gradients:

$$ \frac{ \partial E }{ \partial a_{iq} } = 2 * \sum_{j}
   P_{ij} \left < \chi_{q} | \hat{H} | \phi_{j} \right >
 - E_{ij}    \left < \chi_{q} |    S    | \phi_{j} \right > $$

Where S is the overlap matrix, H is the Hamiltonian, P is the density matrix
and E is the energy-weighted density matrix. \( \chi \) are the functions
belonging to the primitive basis set, while \( \phi \) are the contracted
basis orbitals. All of the matrices presented here need to come from a converged
SCF calculation.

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
structure in [[contract_basis_c]] module (c stands for core). The outer part of
this structure (`atom_contractions`) is an array of length equal to the number
of atoms in the unit cell. Each of these array elements has an internal 2D array
(`coeffs`) containing every  possible (contracted, primitive) pair for said atom,
with each of the array's elements being either the coefficient \( a_{iq} \)
(`a`) or the magnitude \( dE / da_{iq} \) (`dEda`). For example,
`atom_contractions(2)%coeffs(4,13)%a` is the value of \( a_{iq} \)
for contracted orbital n°4 and primitive orbital n°13, belonging to atom n°2.
Analogously, `atom_contractions(3)%coeffs(1,8)%dEda` contains the value of
\( dE / da_{iq} \) for contracted orbital n°1 and primitive n°8 in atom n°4.
This data structure is replicated over all calculation nodes, so all nodes
keep all of the information from all of the contractions.

The module [[contract_basis]], instead, contains the relevant arrays that need
to be kept separate from their regular (contracted) versions. These include
the Overlap, Hkin and Hvkb matrices, the total Hamiltonian, and their sparsity
pattern in the primitive space (represented both in an object and in arrays
`numMp`, `listMp`, and `listMptrp`). Primitive sparsity pattern and matrices
start with the prefix "prim_".

In addition, small modifications were added in other parts of existing
SIESTA structures: atom types now include the number of contracted orbitals,
while atomlists now have the arrays `iaprim`, `iprimit`, `lastpr` and `indxupr`
which perform the same functions as `iaorb`, `iphorb`, `lasto` and `indxuo`.
Also the variables `nopr_s`, `nopr_u` and `nopr_l` are analogous to `no_u`,
`no_s` and `no_l`, indicating the number of primitives in a) the supercell,
b) the unit cell or c) the current node.

## Adaptations of existing routines.
In order to avoid unnecessary complexity and leaving core parts of SIESTA
untouched, the current implementation contains adaptations of the following
subroutines (see contract_* files) for both primitive and contracted spaces:

* hsparse
* overlap
* nlefsm / nlefsm_SO_off
* kinefsm
* dftu

These three have adaptations only to the primitive space:

* dhscf
* vmat / vmatsp
* meshdscf

While following also have adaptations for the contracted space only:

* amn
* phirphi
* spinorb
* overfsm

When refering to "adaptations for the primitive space", this usually means, for
example calls to the (newly implemented) GlobalToLocalPrim instead or
GlobalToLocalOrb, or usage of variables `nopr_l` instead of `no_l`.
Adaptations "for the contracted space" are a bit more complex. These generally
involve performing the calculation in the primitive space, and then adding the
results with the corresponding contraction coefficients to get the magnitude
in the contracted space. For example, in the case of overlap_contracted, we
first calculate the primitive terms \( S_{pq} \) and then add them as:

$$ S_{ij} = \sum_{p}\sum_{q} a_{ip} a_{jq} S_{pq} $$

Of course, hsparse_contracted works a bit differently but the general principle
is the same.
In general, these type of adaptations in the contracted space can get costly,
and as such are only used for post-SCF properties such as gradients. In the
cases of S, H0, Hvkb or Hkin, which all of them involve the same type of
operations when contracting the matrices, we have a "contract_matrix" routine
which is much more efficient and will be mentioned in the following section.

## Routines that involve data transfer between contracted and primitive spaces.
Given the block-cyclic nature of data distribution in SIESTA, we need special
communication routines for those cases when information from both the primitive
and the contracted matrices are needed. These draw inspiration from meshdscf
and [[m_dscfcomm]]; as a matter of fact, contract_communicator is a more generic
adaptation of [[m_dscfcomm]] mixed with createLocalDscfPointers.

There are two distinct cases in which the information is transferred: either
we require primitive space data from a node that has a given contracted orbital,
or we require contracted space data from a node that has a given primitive
orbital. The first case corresponds to [[contract_matrix_m]], while the second
happens in [[contract_dEda]]. In both cases, the module schecomm takes care of
setting up efficient communications, using the new contract_communicator
interface.

For [[contract_matrix_m]], we basically see which nodes contain the primitives
that we need for a given contracted orbital. We then collect the primitive space
data (for example, a row of `prim_S`) to perform the summation into the
contracted space (in this case `S`).

For the second case, [[contract_dEda]], what we require is the rows of the
density matrix (and the energy-weighted version) that belong to all contracted
orbitals in which a given primitive is involved. This means that, given a basis
function \( \chi_{q} \) belonging to atom A, we need al the data corresponding
to contracted orbitals belonging to that same atom A. This is done so in order
to calculate, as the name implies, the \( dE / da_{iq} \) gradients mentioned
before. A Hessian preconditioner is calculated in the same fashion in case
the contraction coefficients are optimized using L-BFGS (optionally also in
CG).
## Optimizing the contraction coefficients.
Contraction coefficients are optimized following a descent direction obtained
either via Conjugate Grandients or L-BFGS algorithms. The loop itself is
controlled in [[siesta_forces_contracted]], and convergence is achieved when
max{|dE/da|} is below a certain absolute value threshold (0.01 by default).

While there are not only one but *two* existing CG modules in SIESTA, the
specifics of this problem combined with the possibility of using LBFGS merited
the creation of a new [[contract_opt]] module. Although the CG-related
parts are similar to those found in [[m_conjgr_old]], we also include here the
possibility of a *diagonal* preconditioner. In the case of LBFGS, we use the
same preconditioner mentioned before as the starting \(H^{0}\) (here H means
the *Hessian*, not the Hamiltonian).

This preconditioner is calculated in a similar fashion as dEda, but
only keeping the second part of the equation and *not* adding over all
possible contracted orbitals \( \phi_{j} \), and keeping only the
same-contraction terms:

$$ H^{0}_{iq} = - E_{ii} \left < \chi_{q} | S | \chi_{q} \right > $$

It is important to notice that this \(H^{0}\) is a vector, or, rather, a
strictly diagonal matrix, which makes calculations easier and avoids a large
memory usage. In general, this preconditioner works excellently with LBFGS
but not that much with CG. As such, it is the default in the first case and
not in the second.

A final method for contraction optimization is also present in SIESTA: DIIS.
This version of DIIS uses the dE/da gradients as an error vector, but
otherwise works as any other DIIS algorithm. However, results are rarely
better than LBFGS or CG, and sometimes it might turn to be numerically
unstable. As such, it is kept here as an experimental option and may be
removed in the future.

## Mixing primtive and contracted spaces
When some species are required to stay in the primitive space instead
of contracting them, we just set the number of contracted orbitals to
the number of primitives, set all (i_orbital, i_primitive) coefficients to 1,
and do not optimize those coefficients.