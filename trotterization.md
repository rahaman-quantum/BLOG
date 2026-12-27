# Trotterization of Spin and Fermionic Hamiltonians

*Mostafizur Rahaman Laskar · December 2026*

Product formulas are the most direct way to simulate quantum dynamics on a quantum computer. They need no ancilla qubits, and their circuits keep the locality of the Hamiltonian. This post presents the theory of Lie-Trotter and Suzuki-Trotter formulas, their error bounds, and their application to spin models and to fermionic Hamiltonians from physics and chemistry. Fermionic systems require a mapping to qubits, and the Jordan-Wigner, parity and Bravyi-Kitaev mappings are derived and compared.

**Conventions.** $\hbar=1$. $\lVert\cdot\rVert$ is the spectral norm. $X_j,Y_j,Z_j$ act on qubit $j$. In Qiskit labels qubit 0 is the rightmost letter, so `IIXZ` is $X_1Z_0$. Ordered products are read from left to right as written, so the rightmost factor acts first.

## 1. The problem

Let the Hamiltonian be a sum of $L$ terms whose exponentials can be implemented directly,

```math
H=\sum_{l=1}^{L}H_l ,\qquad U(t)=e^{-iHt}.
```

If all terms commute, $U(t)=\prod_l e^{-iH_lt}$ exactly. In general they do not, and the time is divided into $r$ steps of length $\tau=t/r$.

## 2. Product formulas

**First order (Lie-Trotter).**

```math
S_1(\tau)=\prod_{l=L}^{1}e^{-i\tau H_l}=e^{-i\tau H_L}\cdots e^{-i\tau H_1},\qquad U(t)\approx S_1(t/r)^r .
```

Trotter proved convergence for $r\to\infty$ [1] (for self-adjoint generators under standard product-formula domain conditions). For two terms the Baker-Campbell-Hausdorff formula gives the leading error:

```math
e^{-i\tau B}e^{-i\tau A}=\exp\!\Big(-i\tau(A+B)+\frac{\tau^2}{2}[A,B]+O(\tau^3)\Big).
```

In Qiskit's `LieTrotter` API example [25], the single-step expansion is:

```math
e^{-it(XI+ZZ)} = e^{-itXI}e^{-itZZ} + \mathcal{O}(t^2).
```

**Second order (symmetric Suzuki-Trotter).**

```math
S_2(\tau)=\prod_{l=1}^{L}e^{-i\tau H_l/2}\;\prod_{l=L}^{1}e^{-i\tau H_l/2}.
```

$S_2(\tau)S_2(-\tau)=I$, so its exponent contains only odd powers of $\tau$ and the error of one step is $O(\tau^3)$. In Qiskit's `SuzukiTrotter` API example [24], the second-order expansion is:

```math
e^{-it(XI+ZZ)} = e^{-it/2XI}e^{-itZZ}e^{-it/2XI} + \mathcal{O}(t^3).
```

**Higher orders.** Suzuki's recursion [2] builds a formula of order $2k$ from five steps of order $2k-2$:

```math
S_{2k}(\tau)=S_{2k-2}(u_k\tau)^2\,S_{2k-2}\big((1-4u_k)\tau\big)\,S_{2k-2}(u_k\tau)^2,\qquad u_k=\frac{1}{4-4^{1/(2k-1)}} .
```

For $k=2$, $u_2=0.41449$ and $1-4u_2=-0.65796$. The middle step runs backward in time; every real product formula beyond second order contains negative steps [3].

**Cost.** Merging adjacent exponentials of the same term, $r$ steps need

| Formula | Exponentials for $r$ steps | Error for fixed $t$ |
|---|---|---|
| $S_1$ | $Lr$ | $O(t^2/r)$ |
| $S_2$ | $2(L-1)r+1$ | $O(t^3/r^2)$ |
| $S_4$ | $10(L-1)r+1$ | $O(t^5/r^4)$ |

## 3. Error bounds

Childs, Su, Tran, Wiebe and Zhu derived bounds that depend on commutators instead of norms [4]. For the first-order formula,

```math
\big\lVert S_1(t/r)^r-e^{-iHt}\big\rVert\le\frac{t^2}{2r}\sum_{l=1}^{L-1}\Big\lVert\Big[\sum_{m>l}H_m,\;H_l\Big]\Big\rVert ,
```

and for two terms and the second-order formula,

```math
\big\lVert e^{-i\tau A/2}e^{-i\tau B}e^{-i\tau A/2}-e^{-i\tau(A+B)}\big\rVert\le\frac{\tau^3}{12}\big\lVert[B,[B,A]]\big\rVert+\frac{\tau^3}{24}\big\lVert[A,[A,B]]\big\rVert .
```

For a formula of order $p$, the error is $O(\tilde\alpha_p t^{p+1}/r^p)$, where $\tilde\alpha_p$ is the sum of the norms of all nested commutators of $p+1$ terms. A local Hamiltonian has few nonzero commutators, and for a nearest-neighbour chain of $n$ spins the gate count becomes $O\big((nt)^{1+1/p}/\varepsilon^{1/p}\big)$ [4].

**Two groups.** If $H=A+B$ with $S_1(\tau)=e^{-i\tau B}e^{-i\tau A}$, then

```math
S_1(\tau)^r=e^{i\tau A/2}\,S_2(\tau)^r\,e^{-i\tau A/2}.
```

The two formulas differ only by a similarity transformation at the beginning and the end. They have the same eigenvalues, and for an initial basis state with $A$ diagonal they give the same probabilities in the computational basis [5]. This happens whenever the terms form two groups of mutually commuting terms, which is common in the examples below.

## 4. From Pauli strings to gates

After mapping to qubits, every term is a Pauli string $P$ with a real coefficient. Its exponential needs a basis change $V$ that turns each $X$ and $Y$ into $Z$, a ladder of CNOT gates that computes the parity, and one rotation [6]:

```math
e^{-i\theta P/2}=V^\dagger\,C^\dagger\,R_z(\theta)\,C\,V,
```

with $V=H$ for $X$ and $V=R_x(\pi/2)$ for $Y$. A string of weight $w$ (number of non-identity factors) costs $2(w-1)$ CNOT gates. The Pauli weight therefore determines the cost of a Trotter step.

## 5. Spin Hamiltonians

Spin-$`\frac{1}{2}`$ models act directly on qubits. Two standard examples on a chain:

```math
H_{\mathrm{TFIM}}=-J\sum_{j}Z_jZ_{j+1}-h\sum_jX_j ,\qquad
H_{\mathrm{XXZ}}=J\sum_j\big(X_jX_{j+1}+Y_jY_{j+1}+\Delta\,Z_jZ_{j+1}\big)+\sum_jh_jZ_j .
```

For nearest-neighbour interactions, split the bonds into even bonds $(0,1),(2,3),\dots$ and odd bonds $(1,2),(3,4),\dots$. The terms of each group act on disjoint pairs and commute, so each group is exponentiated exactly in constant depth. The Trotter error comes only from the commutators between the groups.

### Example: Ising chain in a tilted field

The IBM Quantum Learning lesson on quantum simulation uses [7]

```math
H=-J\sum_{j}Z_jZ_{j+1}-h\sum_j\big(\sin\alpha\,Z_j+\cos\alpha\,X_j\big),\qquad J=0.2,\;h=1.2,\;\alpha=\pi/8,
```

with one product-formula step per $\Delta t=0.5$. The figure shows three spins started in $|001\rangle$.

![Energy and magnetization of three Ising spins for three product formulas and the exact evolution](images/trotterization-ising.png)

The exact energy is conserved. Its largest deviation up to $t=30$ is 0.389 for $S_1$, 0.115 for $S_2$ and 0.002 for $S_4$. The magnetization $\tfrac13\sum_j\langle Z_j\rangle$ is the same for $S_1$ and $S_2$, an instance of the two-group identity of Section 3: the $Z$ terms form one group and the $X$ terms the other.

### Example: Heisenberg benchmark

Childs, Maslov, Nam, Ross and Su compared simulation algorithms on the Heisenberg ring with a random field [8],

```math
H=\sum_{j=1}^{n}\big(\vec\sigma_j\cdot\vec\sigma_{j+1}+h_jZ_j\big),\qquad h_j\in[-1,1],\quad t=n,\quad\varepsilon=10^{-3}.
```

For $n=3$ (with $h=(-0.025,-0.642,0.821)$ from a fixed random seed) the error falls with slopes $-1$, $-2$ and $-4$, below the bounds of Section 3:

![Spectral-norm error of three product formulas against the number of steps, with the first- and second-order commutator bounds](images/trotterization-error.png)

| Formula | Steps from the bound | Steps needed | Exponentials |
|---|---|---|---|
| $S_1$ | 171,908 | 9,114 | 109,368 |
| $S_2$ | 782 | 181 | 3,983 |
| $S_4$ | – | 18 | 1,981 |

The bounds are rigorous but pessimistic, as also found in [8].

## 6. Fermionic Hamiltonians

Electrons are described by creation and annihilation operators $a_p^\dagger,a_p$ on spin orbitals $p=0,\dots,N-1$, with

```math
\{a_p,a_q^\dagger\}=\delta_{pq},\qquad \{a_p,a_q\}=\{a_p^\dagger,a_q^\dagger\}=0 .
```

**Electronic structure.** In the Born-Oppenheimer approximation the molecular Hamiltonian is [9]

```math
H=\sum_{pq}h_{pq}\,a_p^\dagger a_q+\frac12\sum_{pqrs}h_{pqrs}\,a_p^\dagger a_q^\dagger a_r a_s ,
```

```math
h_{pq}=\int\!dx\,\phi_p^*(x)\Big(-\frac{\nabla^2}{2}-\sum_I\frac{Z_I}{\lvert\mathbf r-\mathbf R_I\rvert}\Big)\phi_q(x),\qquad
h_{pqrs}=\int\!dx_1dx_2\,\frac{\phi_p^*(x_1)\phi_q^*(x_2)\phi_r(x_2)\phi_s(x_1)}{\lvert\mathbf r_1-\mathbf r_2\rvert}.
```

The integrals are computed classically, for example with PySCF [10]. The number of terms grows as $O(N^4)$.

**Fermi-Hubbard model.** For lattice electrons with hopping $t$ and on-site repulsion $U$ [11],

```math
H=-t\sum_{\langle ij\rangle,\sigma}\big(a_{i\sigma}^\dagger a_{j\sigma}+a_{j\sigma}^\dagger a_{i\sigma}\big)+U\sum_i n_{i\uparrow}n_{i\downarrow},\qquad n_{i\sigma}=a_{i\sigma}^\dagger a_{i\sigma}.
```

## 7. Mapping fermions to qubits

A mapping must reproduce the anticommutation relations with Pauli operators. Each of the three standard mappings stores one bit per mode, but they store different information.

### Jordan-Wigner

Qubit $j$ stores the occupation $n_j$ [12]. A string of $Z$ operators supplies the fermionic sign $(-1)^{\sum_{k \lt j} n_k}$:

```math
a_j^\dagger=\Big(\prod_{k \lt j}Z_k\Big)\,\frac{X_j-iY_j}{2},\qquad a_j=\Big(\prod_{k \lt j}Z_k\Big)\,\frac{X_j+iY_j}{2},\qquad n_j=\frac{I-Z_j}{2}.
```

For $p<q$ a hopping term becomes

```math
a_p^\dagger a_q+a_q^\dagger a_p=\frac12\Big(X_p\,Z_{p+1}\cdots Z_{q-1}\,X_q+Y_p\,Z_{p+1}\cdots Z_{q-1}\,Y_q\Big).
```

The weight is $q-p+1$, up to $N$. The two strings commute, so their exponential is exact. For modes 0 and 2:

![Circuit for exp(-i theta (X0 Z1 X2 + Y0 Z1 Y2)/2): basis change, CNOT ladder over three qubits, rotation, and inverse](images/trotterization-hopping-circuit.png)

### Parity

Qubit $j$ stores the parity $\sum_{k\le j}n_k \bmod 2$ [13]. The sign is now local, but creating a particle changes all higher parities:

```math
a_j^\dagger=\frac12\,X_{N-1}\cdots X_{j+1}\big(X_jZ_{j-1}-iY_j\big),
```

with the boundary convention $Z_{-1}\equiv I$ for $j=0$.

### Bravyi-Kitaev

Qubit $j$ stores the parity of a set of modes defined by a binary tree [14, 13]. Both occupation and parity information then need only $O(\log N)$ qubits:

```math
a_j^\dagger=\frac12\Big(X_{U(j)}\,X_j\,Z_{P(j)}-i\,X_{U(j)}\,Y_j\,Z_{\rho(j)}\Big),\qquad X_S=\prod_{k\in S}X_k .
```

The update set $U(j)$ contains the qubits (following the standard exclusion of $j$ from the explicit $X_j$ factor) whose stored parity updates when $n_j$ flips. The parity set $P(j)$ contains the qubits whose sum is $\sum_{k<j}n_k$. The flip set $F(j)$ contains the qubits with $n_j=q_j\oplus\sum_{k\in F(j)}q_k$, and $\rho(j)=P(j)$ for even $j$ and $\rho(j)=P(j)\setminus F(j)$ for odd $j$. The qubit storing mode $j$ follows the Fenwick-tree rule: qubit $j$ stores $n_k$ for $j-\mathrm{lowbit}(j+1)<k\le j$ [15].

**Pauli weight.** The figure shows the weight of the Pauli strings of all hopping terms $a_p^\dagger a_q+\mathrm{h.c.}$, $p<q$, as a function of the number of modes:

![Largest and mean Pauli weight of hopping terms for Jordan-Wigner and Bravyi-Kitaev, 8 to 64 modes](images/trotterization-pauli-weight.png)

| Modes $N$ | 8 | 16 | 32 | 64 |
|---|---|---|---|---|
| Jordan-Wigner, largest / mean | 8 / 4.0 | 16 / 6.7 | 32 / 12.0 | 64 / 22.7 |
| Parity, largest / mean | 8 / 3.9 | 16 / 6.6 | 32 / 12.0 | 64 / 22.6 |
| Bravyi-Kitaev, largest / mean | 5 / 3.6 | 7 / 5.0 | 9 / 6.6 | 11 / 8.4 |

**The mapping does not change the Trotter error.** All three are linear encodings $\lvert n\rangle\mapsto\lvert Bn \bmod 2\rangle$ with an invertible binary matrix $B$. They are related by a CNOT circuit, which maps every Pauli string to a single Pauli string. For the same order of the fermionic terms, the product formula in one mapping is the product formula in another, conjugated by this circuit. The error is identical; only the number of gates differs.

**Symmetry reduction.** The particle numbers $N_\uparrow$ and $N_\downarrow$ are conserved. In the parity mapping with all spin-up orbitals before all spin-down orbitals, two qubits store the parities of $N_\uparrow$ and of $N_\uparrow+N_\downarrow$. Their values are fixed, and both qubits can be removed [16].

## 8. Chemistry example: molecular hydrogen

For $\mathrm H_2$ in the STO-3G basis at a bond length of 0.735 Å there are four spin orbitals. The Jordan-Wigner Hamiltonian has 15 Pauli strings: eleven built from $I$ and $Z$, and four exchange strings $XXXX$, $YYYY$, $XXYY$, $YYXX$. With the reduction of Section 7 it becomes the two-qubit Hamiltonian used in IBM Quantum Learning [17, 18]:

```math
H=-1.052373\,II+0.397937\,IZ-0.397937\,ZI-0.011280\,ZZ+0.180931\,XX\quad(\text{hartree}).
```

Its lowest eigenvalue is the electronic ground-state energy $E_0=-1.857275$ hartree; with the nuclear repulsion of 0.719969 hartree the total energy is $-1.137306$ hartree.

Phase estimation reads $E_0$ from an eigenphase of the evolution operator; with a Trotterized evolution this was demonstrated on superconducting qubits [19]. If $S(t)$ has the eigenvalue $e^{-i\theta}$ on the ground state, the estimate is $\theta/t$. For $t=1$ and $r$ steps the errors are (millihartree):

| Steps $r$ | $S_1$ | $S_2$ | $S_4$ |
|---|---|---|---|
| 1 | 4.445 | 4.445 | −0.031 |
| 2 | 1.071 | 1.071 | −0.0021 |
| 4 | 0.265 | 0.265 | −0.00013 |
| 8 | 0.066 | 0.066 | −0.0000083 |

The values are the same for the Jordan-Wigner, Bravyi-Kitaev and reduced parity Hamiltonians, as stated in Section 7. $S_1$ and $S_2$ agree because the 15 strings form two commuting groups (Section 3); their error decreases by a factor of 4 when $r$ doubles.

## 9. Physics example: the Hubbard dimer

For two sites, order the modes as $(1\!\uparrow,2\!\uparrow,1\!\downarrow,2\!\downarrow)$ on qubits 0 to 3. Jordan-Wigner gives

```math
H_T=-\frac t2\big(X_0X_1+Y_0Y_1+X_2X_3+Y_2Y_3\big),\qquad
H_U=\frac U4\Big[(I-Z_0)(I-Z_2)+(I-Z_1)(I-Z_3)\Big].
```

Adjacent modes need no $Z$ strings. At half filling the ground-state energy is

```math
E_0=\frac{U-\sqrt{U^2+16t^2}}{2}.
```

$H_T$ and $H_U$ each consist of commuting terms, and $[H_T,H_U]$ is proportional to $tU$. The Trotter error therefore vanishes at $U=0$ and grows with the interaction. The figure shows the error of the eigenphase estimate for one step $\tau=0.25/t$:

![Error of the Trotterized ground-state energy of the Hubbard dimer as a function of U/t for three product formulas](images/trotterization-hubbard.png)

At $U=4t$ the error is $0.062\,t$ for $S_1$ and $S_2$ and $5.5\times10^{-4}\,t$ for $S_4$.

## 10. In Qiskit

Qiskit Nature [18] provides the electronic Hamiltonian through PySCF and the three mappings. `PauliEvolutionGate` with `LieTrotter` [25] or `SuzukiTrotter` [24] builds the product formula [20].

```python
from qiskit import QuantumCircuit
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp
from qiskit.synthesis import LieTrotter, SuzukiTrotter
from qiskit.transpiler import generate_preset_pass_manager
from qiskit_nature.second_q.drivers import PySCFDriver
from qiskit_nature.second_q.mappers import BravyiKitaevMapper, JordanWignerMapper, ParityMapper

# Minimal two-term example matching the O(t^2) and O(t^3) expansions in Section 2
H_example = SparsePauliOp.from_list([("XI", 1.0), ("ZZ", 1.0)])
lie_step = PauliEvolutionGate(H_example, time=1.0, synthesis=LieTrotter(reps=1))
suzuki_step = PauliEvolutionGate(H_example, time=1.0, synthesis=SuzukiTrotter(order=2, reps=1))

problem = PySCFDriver(atom="H 0 0 0; H 0 0 0.735", basis="sto3g").run()
fermionic_op = problem.hamiltonian.second_q_op()

mappers = {"Jordan-Wigner": JordanWignerMapper(),
           "Bravyi-Kitaev": BravyiKitaevMapper(),
           "Parity, reduced": ParityMapper(num_particles=problem.num_particles)}
pm = generate_preset_pass_manager(optimization_level=1, basis_gates=["cx", "rz", "sx", "x"], seed_transpiler=1)

for name, mapper in mappers.items():
    H = mapper.map(fermionic_op).simplify()
    circuit = QuantumCircuit(H.num_qubits)
    circuit.append(PauliEvolutionGate(H, time=1.0, synthesis=SuzukiTrotter(order=2)), circuit.qubits)
    print(name, H.num_qubits, len(H), pm.run(circuit).count_ops().get("cx", 0))

# First-order Lie-Trotter example on the same mapped operator
lie_circuit = QuantumCircuit(H.num_qubits)
lie_circuit.append(PauliEvolutionGate(H, time=1.0, synthesis=LieTrotter(reps=1)), lie_circuit.qubits)

# Jordan-Wigner    4 15 24
# Bravyi-Kitaev    4 15 26
# Parity, reduced  2  5  2
```

For four modes Bravyi-Kitaev brings no advantage. Its benefit grows with the number of modes, as the Pauli-weight figure shows. Installation: `pip install qiskit qiskit-nature pyscf`; PySCF runs on Linux and macOS.

## 11. Further reading

- **qDRIFT** samples terms with probability $\lvert c_l\rvert/\lambda$, $\lambda=\sum_l\lvert c_l\rvert$, and needs $O(\lambda^2t^2/\varepsilon)$ exponentials independent of $L$ [21].
- **Multi-product formulas** combine expectation values from several step numbers to cancel leading error terms with shallow circuits [22].
- **Qubitization** and quantum signal processing reach the optimal query complexity $O\big(\lambda t+\log(1/\varepsilon)\big)$ with ancilla qubits [23].

## References

1. H. F. Trotter, "On the product of semi-groups of operators," *Proc. Amer. Math. Soc.*, vol. 10, pp. 545–551, 1959. https://doi.org/10.1090/S0002-9939-1959-0108732-6
2. M. Suzuki, "General theory of fractal path integrals with applications to many-body theories and statistical physics," *J. Math. Phys.*, vol. 32, pp. 400–407, 1991. https://doi.org/10.1063/1.529425
3. N. Hatano and M. Suzuki, "Finding exponential product formulas of higher orders," in *Quantum Annealing and Other Optimization Methods*, Lecture Notes in Physics, Springer, 2005, pp. 37–68. https://doi.org/10.1007/11526216_2
4. A. M. Childs, Y. Su, M. C. Tran, N. Wiebe, and S. Zhu, "Theory of Trotter error with commutator scaling," *Phys. Rev. X*, vol. 11, 011020, 2021. https://doi.org/10.1103/PhysRevX.11.011020
5. D. Layden, "First-order Trotter error from a second-order perspective," *Phys. Rev. Lett.*, vol. 128, 210501, 2022. https://doi.org/10.1103/PhysRevLett.128.210501
6. M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*. Cambridge University Press, 2010. https://doi.org/10.1017/CBO9780511976667
7. IBM Quantum Learning, "Utility-scale quantum computing: Quantum simulation." https://quantum.cloud.ibm.com/learning/en/courses/utility-scale-quantum-computing/quantum-simulation
8. A. M. Childs, D. Maslov, Y. Nam, N. J. Ross, and Y. Su, "Toward the first quantum simulation with quantum speedup," *Proc. Natl. Acad. Sci. USA*, vol. 115, pp. 9456–9461, 2018. https://doi.org/10.1073/pnas.1801723115
9. S. McArdle, S. Endo, A. Aspuru-Guzik, S. C. Benjamin, and X. Yuan, "Quantum computational chemistry," *Rev. Mod. Phys.*, vol. 92, 015003, 2020. https://doi.org/10.1103/RevModPhys.92.015003
10. Q. Sun *et al.*, "Recent developments in the PySCF program package," *J. Chem. Phys.*, vol. 153, 024109, 2020. https://doi.org/10.1063/5.0006074
11. J. Hubbard, "Electron correlations in narrow energy bands," *Proc. R. Soc. Lond. A*, vol. 276, pp. 238–257, 1963. https://doi.org/10.1098/rspa.1963.0204
12. P. Jordan and E. Wigner, "Über das Paulische Äquivalenzverbot," *Z. Phys.*, vol. 47, pp. 631–651, 1928. https://doi.org/10.1007/BF01331938
13. J. T. Seeley, M. J. Richard, and P. J. Love, "The Bravyi-Kitaev transformation for quantum computation of electronic structure," *J. Chem. Phys.*, vol. 137, 224109, 2012. https://doi.org/10.1063/1.4768229
14. S. B. Bravyi and A. Yu. Kitaev, "Fermionic quantum computation," *Ann. Phys.*, vol. 298, pp. 210–226, 2002. https://doi.org/10.1006/aphy.2002.6254
15. V. Havlíček, M. Troyer, and J. D. Whitfield, "Operator locality in the quantum simulation of fermionic models," *Phys. Rev. A*, vol. 95, 032332, 2017. https://doi.org/10.1103/PhysRevA.95.032332
16. S. Bravyi, J. M. Gambetta, A. Mezzacapo, and K. Temme, "Tapering off qubits to simulate fermionic Hamiltonians," arXiv:1701.08213, 2017. https://doi.org/10.48550/arXiv.1701.08213
17. IBM Quantum Learning, "Variational algorithm design: Examples and applications." https://quantum.cloud.ibm.com/learning/en/courses/variational-algorithm-design/examples-and-applications
18. Qiskit Nature documentation, "Qubit mappers." https://qiskit-community.github.io/qiskit-nature/tutorials/06_qubit_mappers.html
19. P. J. J. O'Malley *et al.*, "Scalable quantum simulation of molecular energies," *Phys. Rev. X*, vol. 6, 031007, 2016. https://doi.org/10.1103/PhysRevX.6.031007
20. A. Javadi-Abhari *et al.*, "Quantum computing with Qiskit," arXiv:2405.08810, 2024. https://doi.org/10.48550/arXiv.2405.08810
21. E. Campbell, "Random compiler for fast Hamiltonian simulation," *Phys. Rev. Lett.*, vol. 123, 070503, 2019. https://doi.org/10.1103/PhysRevLett.123.070503
22. A. Carrera Vazquez, D. J. Egger, D. Ochsner, and S. Woerner, "Well-conditioned multi-product formulas for hardware-friendly Hamiltonian simulation," *Quantum*, vol. 7, 1067, 2023. https://doi.org/10.22331/q-2023-07-25-1067
23. G. H. Low and I. L. Chuang, "Hamiltonian simulation by qubitization," *Quantum*, vol. 3, 163, 2019. https://doi.org/10.22331/q-2019-07-12-163
24. IBM Quantum Documentation, "Qiskit API: `qiskit.synthesis.SuzukiTrotter`." https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.synthesis.SuzukiTrotter
25. IBM Quantum Documentation, "Qiskit API: `qiskit.synthesis.LieTrotter`." https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.synthesis.LieTrotter

**Code:** M. R. Laskar, "Hamiltonian Simulation with Qiskit 2.x," version 1.0.0, 2026. https://github.com/rahaman-quantum/Hamiltonian-Simulation
