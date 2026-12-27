# Hamiltonian Simulation: From Quantum Dynamics to Graph Problems

// *Mostafizur Rahaman · December 2026*

Atoms, molecules and magnets change with time according to the laws of quantum mechanics. **Hamiltonian simulation** is the task of computing this change with a quantum computer. The same method also applies to graphs and to optimization problems on graphs.

This post introduces the subject from the beginning. Each term is defined when it first appears. 

// The code is in the notebook [`hamiltonian_simulation_with_qiskit.ipynb`](https://github.com/rahaman-quantum/Hamiltonian-Simulation/blob/main/hamiltonian_simulation_with_qiskit.ipynb).

## 1. The qubit

The word **qubit** is short for *quantum bit* [1]. A qubit is the fundamental unit of quantum information. Physically it is a quantum system with two levels, written $`|0\rangle`$ and $`|1\rangle`$. Its state is a vector with two complex entries [2]:

```math
|\psi\rangle=\alpha|0\rangle+\beta|1\rangle=\begin{pmatrix}\alpha\\ \beta\end{pmatrix},\qquad |\alpha|^2+|\beta|^2=1 .
```

The number $`\alpha`$ is the **amplitude** of level 0, and $`\beta`$ is the amplitude of level 1. A measurement returns one of two outcomes:

- outcome 0 with probability $`|\alpha|^2`$,
- outcome 1 with probability $`|\beta|^2`$.

If both amplitudes are nonzero, the state is a **superposition** of $`|0\rangle`$ and $`|1\rangle`$. The figure shows the state with $`\alpha=\sqrt{0.75}`$ and $`\beta=\sqrt{0.25}`$ as an arrow on the **Bloch sphere**, together with its measurement probabilities.

![State of one qubit on the Bloch sphere and its measurement probabilities 0.75 and 0.25](images/hamiltonian-simulation-qubit.png)

A register of $`n`$ qubits has $`2^n`$ basis states, from $`00\ldots0`$ to $`11\ldots1`$, and its state has $`2^n`$ amplitudes. For $`n=50`$ this is about $`10^{15}`$ complex numbers, which is why a direct simulation on a classical computer becomes impossible as $`n`$ grows. The amplitudes cannot be read out directly: one measurement of all qubits returns a single string of $`n`$ bits.

## 2. The Hamiltonian and time evolution

The **Hamiltonian** $`H`$ is the operator of the total energy of a quantum system. For $`n`$ qubits it is a $`2^n\times2^n`$ Hermitian matrix, $`H=H^\dagger`$. Its eigenvalues are the possible energies of the system, and the eigenvector of the lowest eigenvalue is the **ground state**.

The Hamiltonian also determines how the state changes with time, through the Schrödinger equation. For a Hamiltonian that does not depend on time, and in units with $`\hbar=1`$, the solution is

```math
|\psi(t)\rangle=e^{-iHt}\,|\psi(0)\rangle .
```

The matrix $`e^{-iHt}`$ is unitary, so it is a valid quantum operation. **Hamiltonian simulation** means: given $`H`$, a time $`t`$ and an accuracy $`\varepsilon`$, find a quantum circuit $`U`$ with $`\lVert U-e^{-iHt}\rVert\le\varepsilon`$.

Feynman proposed quantum computers for this purpose in 1982 [3]. Lloyd showed in 1996 that they can do it efficiently when the Hamiltonian is a sum of local interactions [4].

## 3. Pauli strings

Every Hermitian matrix on qubits is a real linear combination of **Pauli strings**, which are tensor products of the matrices

```math
I=\begin{pmatrix}1&0\\0&1\end{pmatrix},\quad X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad Y=\begin{pmatrix}0&-i\\i&0\end{pmatrix},\quad Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.
```

An example is the Ising model of two spins in a transverse field:

```math
H=-J\,Z_0Z_1-h\,(X_0+X_1).
```

The first term is the interaction of the two spins, and the second term is the effect of the field. The exponential of a single Pauli string is a simple circuit: $`e^{-i\theta X/2}`$ is the rotation gate $`R_X(\theta)`$, and $`e^{-i\theta ZZ/2}`$ is the gate $`R_{ZZ}(\theta)`$ [5].

## 4. Trotterization

Let $`H=A+B`$. If $`A`$ and $`B`$ **commute**, $`AB=BA`$, then $`e^{-i(A+B)t}=e^{-iAt}e^{-iBt}`$ exactly. In general they do not commute, and this product has an error. The remedy is to divide the time $`t`$ into $`r`$ short steps of length $`\tau=t/r`$. The result is a **product formula**, and the method is called **Trotterization**.

**Lie-Trotter formula (first order):**

```math
e^{-iHt}\approx\left(e^{-iA\tau}\,e^{-iB\tau}\right)^r .
```

**Suzuki-Trotter formula (second order)** [6]:

```math
e^{-iHt}\approx\left(e^{-iA\tau/2}\,e^{-iB\tau}\,e^{-iA\tau/2}\right)^r .
```

One step of each formula for the two-spin Ising model:

![Circuits of one Lie-Trotter step and one second-order Suzuki-Trotter step for two spins](images/hamiltonian-simulation-trotter-step.png)

The next figure shows a calculation for one qubit with $`H=\tfrac12(X+Z)`$. The state moves on the Bloch sphere. The Lie-Trotter path approaches the exact path as the number of steps $`r`$ increases.

![Exact path and Lie-Trotter path on the Bloch sphere for 1, 3 and 12 steps](images/hamiltonian-simulation-trotter-path.png)

For a fixed time, the error is proportional to $`1/r`$ for the first-order formula, $`1/r^2`$ for the second-order formula and $`1/r^4`$ for the fourth-order formula [7]. The effect is large. The table refers to a benchmark from the literature, the Heisenberg model with a random field [8], here for three spins, $`t=3`$ and $`\varepsilon=10^{-3}`$:

| Formula | Steps $`r`$ | Exponentials of Pauli strings |
|---|---|---|
| Lie-Trotter | 9,114 | 109,368 |
| Suzuki-Trotter, order 2 | 181 | 3,983 |
| Suzuki-Trotter, order 4 | 18 | 1,981 |

## 5. Example: a particle in a potential

The state of a particle on a line is its **wave function** $`\psi(x)`$, and $`|\psi(x)|^2`$ is the probability density of its position. On a grid of eight points, $`\psi`$ is stored in the eight amplitudes of three qubits [9].

We take the harmonic potential $`V(x)=x^2/2`$, the standard model of a vibration such as that of a chemical bond near its equilibrium length. The initial state is a **coherent state**. Its exact solution is known: the density keeps its shape, and its centre oscillates like a classical particle.

![Exact density of a coherent state and the result of a three-qubit simulation at three times](images/hamiltonian-simulation-wave-packet.png)

The three-qubit simulation with eight steps deviates from the exact density by at most 0.012.

## 6. Noise limits the number of steps

On present processors every gate has a small error. More steps reduce the Trotter error and increase the number of gates, so there is an optimal number of steps [10].

The figure uses a Heisenberg chain of three spins at $`t=1.5`$. The noise model is built from the calibration data of the IBM processor `ibm_torino`. The **Hellinger fidelity** compares the measured distribution with the exact one and equals 1 if they are identical.

![Hellinger fidelity against the number of steps for the ideal circuit and for the noise model](images/hamiltonian-simulation-steps-and-noise.png)

The ideal circuit improves with every added step. With noise, the highest fidelity is reached at three to four steps.

## 7. Graphs as Hamiltonians

A **graph** $`G=(V,E)`$ is a set $`V`$ of vertices and a set $`E`$ of edges, where each edge joins two vertices. Graphs describe networks: cities and roads, computers and links, atoms and bonds.

The **adjacency matrix** $`A`$ has $`A_{ij}=1`$ if the vertices $`i`$ and $`j`$ are joined by an edge, and $`A_{ij}=0`$ otherwise. The graph determines the matrix, and the matrix determines the graph.

![Graph with four vertices in a cycle and its adjacency matrix](images/hamiltonian-simulation-adjacency-matrix.png)

For an undirected graph $`A`$ is real and symmetric. It is therefore Hermitian and can serve as a Hamiltonian. There are two common constructions:

| | Vertices as basis states | Vertices as qubits |
|---|---|---|
| Hamiltonian | $`H=A`$ | one interaction per edge, for example $`\sum_{(i,j)\in E}Z_iZ_j`$ |
| Qubits for $`n`$ vertices | $`\lceil\log_2n\rceil`$ | $`n`$ |
| Used for | quantum walks | spin models, optimization |

**Quantum walk.** With $`H=A`$, the evolution $`e^{-iAt}`$ is the **continuous-time quantum walk** on the graph [11]. The figure shows the probability of each vertex for a walk that starts at vertex 0.

![Probabilities of a quantum walk on the four-vertex cycle at t = 0, pi/4 and pi/2](images/hamiltonian-simulation-quantum-walk.png)

At $`t=\pi/2`$ the walker is at the opposite vertex 2 with probability 1. The paths through vertices 1 and 3 interfere constructively there, and the amplitudes of all other vertices vanish. This is called **perfect state transfer** [12]. A classical random walk on this graph does not reach vertex 2 with probability 1 at any time.

## 8. Max-Cut and QUBO

**Max-Cut** is the following problem: divide the vertices of a graph into two sets such that the number of edges between the sets is as large as possible. The problem is NP-hard [13], and no algorithm is known that solves all instances efficiently.

Give each vertex a binary variable $`x_i\in\{0,1\}`$ that names its set. An edge $`(i,j)`$ is cut if $`x_i\neq x_j`$, that is, if $`x_i+x_j-2x_ix_j=1`$. Max-Cut is then

```math
\min_{x\in\{0,1\}^n}\;-\sum_{(i,j)\in E}\left(x_i+x_j-2x_ix_j\right).
```

This is a **QUBO** problem (quadratic unconstrained binary optimization): the minimization of a polynomial of degree at most two in binary variables, without constraints. The substitution $`x_i\to(1-Z_i)/2`$ turns it into a Hamiltonian [14]:

```math
H=-\frac12\sum_{(i,j)\in E}\left(1-Z_iZ_j\right).
```

Each bit string is an eigenstate of $`H`$, and its energy is the negative number of cut edges. The ground states are the maximum cuts.

**Variables with more than two values.** In graph coloring, each vertex receives one of $`k`$ colors, and the ends of every edge must have different colors. A color can be encoded in two ways:

| Encoding | Definition | Four colors | Qubits per vertex |
|---|---|---|---|
| **One-hot** | one bit per color, exactly one bit equals 1 | 0001, 0010, 0100, 1000 | $`k`$ |
| **Binary** | the color number in binary form | 00, 01, 10, 11 | $`\lceil\log_2k\rceil`$ |

One-hot encoding leads to a QUBO, with a penalty term for strings that violate the rule "exactly one". Binary encoding needs fewer qubits, but for four colors the cost function contains products of four variables. A problem of degree higher than two is called **HOBO** (higher-order binary optimization), and its circuits need more gates per term [15].

## 9. QAOA

The **quantum approximate optimization algorithm** (QAOA) [16] searches for low-energy states of such a Hamiltonian. It is a hybrid method: a quantum processor prepares and measures a state, and a classical optimizer adjusts the parameters. With $`p`$ layers the state is

```math
|\gamma,\beta\rangle=e^{-i\beta_pH_M}e^{-i\gamma_pH}\cdots e^{-i\beta_1H_M}e^{-i\gamma_1H}\,|+\rangle^{\otimes n},\qquad H_M=\sum_iX_i .
```

1. The initial state $`|+\rangle^{\otimes n}`$ gives every bit string the same amplitude.
2. The evolution under the cost Hamiltonian $`H`$ gives each bit string a phase that depends on its cost.
3. The evolution under the mixer $`H_M`$ lets the amplitudes interfere, which changes the probabilities.
4. The classical optimizer varies the angles $`\gamma`$ and $`\beta`$ to minimize the average energy.

Each layer has the same form as a Lie-Trotter step, here with adjustable angles. The example is the five-vertex graph of the IBM Quantum tutorial [17], with $`p=2`$.

![A maximum cut of the five-vertex graph, and the distribution of the number of cut edges for uniform sampling and for QAOA](images/hamiltonian-simulation-max-cut.png)

The maximum cut has five edges. In an ideal simulation, a measurement of the optimized state returns a maximum cut with probability 0.41. Uniform random sampling has the probability 0.125.

This instance has only 32 bit strings and is solved at once by a classical computer. Whether QAOA can outperform the best classical algorithms on large problems is an open research question [18].

## 10. An example

The program decomposes the adjacency matrix of the four-vertex cycle into Pauli strings and runs the quantum walk of Section 7 with Qiskit [19].

```python
import numpy as np                                      # arrays
from qiskit import QuantumCircuit                       # quantum circuits
from qiskit.circuit.library import PauliEvolutionGate   # evolution exp(-iHt)
from qiskit.quantum_info import SparsePauliOp, Statevector

A = np.array([[0, 1, 0, 1],
              [1, 0, 1, 0],
              [0, 1, 0, 1],
              [1, 0, 1, 0]])

H = SparsePauliOp.from_operator(A)                      # Pauli strings of A
print(H.to_list())                                      # IX and XX, coefficients 1

circuit = QuantumCircuit(2)
circuit.append(PauliEvolutionGate(H, time=np.pi / 2), [0, 1])
circuit = circuit.decompose()                           # rotation gates

print(Statevector(circuit).probabilities().round(3))    # [0. 0. 1. 0.]
```

The two Pauli strings commute, so the circuit is exact. The notebook continues with transpilation, larger examples and a noise model.

## References

1. B. Schumacher, "Quantum coding," *Phys. Rev. A*, vol. 51, pp. 2738–2747, 1995. https://doi.org/10.1103/PhysRevA.51.2738
2. IBM Quantum Learning, "Basics of quantum information: Single systems." https://quantum.cloud.ibm.com/learning/en/courses/basics-of-quantum-information/single-systems/quantum-information
3. R. P. Feynman, "Simulating physics with computers," *Int. J. Theor. Phys.*, vol. 21, pp. 467–488, 1982. https://doi.org/10.1007/BF02650179
4. S. Lloyd, "Universal quantum simulators," *Science*, vol. 273, pp. 1073–1078, 1996. https://doi.org/10.1126/science.273.5278.1073
5. M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*. Cambridge University Press, 2010. https://doi.org/10.1017/CBO9780511976667
6. M. Suzuki, "General theory of fractal path integrals with applications to many-body theories and statistical physics," *J. Math. Phys.*, vol. 32, pp. 400–407, 1991. https://doi.org/10.1063/1.529425
7. A. M. Childs, Y. Su, M. C. Tran, N. Wiebe, and S. Zhu, "Theory of Trotter error with commutator scaling," *Phys. Rev. X*, vol. 11, 011020, 2021. https://doi.org/10.1103/PhysRevX.11.011020
8. A. M. Childs, D. Maslov, Y. Nam, N. J. Ross, and Y. Su, "Toward the first quantum simulation with quantum speedup," *Proc. Natl. Acad. Sci. USA*, vol. 115, pp. 9456–9461, 2018. https://doi.org/10.1073/pnas.1801723115
9. G. Benenti and G. Strini, "Quantum simulation of the single-particle Schrödinger equation," *Am. J. Phys.*, vol. 76, pp. 657–662, 2008. https://doi.org/10.1119/1.2894532
10. G. C. Knee and W. J. Munro, "Optimal Trotterization in universal quantum simulators under faulty control," *Phys. Rev. A*, vol. 91, 052327, 2015. https://doi.org/10.1103/PhysRevA.91.052327
11. E. Farhi and S. Gutmann, "Quantum computation and decision trees," *Phys. Rev. A*, vol. 58, pp. 915–928, 1998. https://doi.org/10.1103/PhysRevA.58.915
12. M. Christandl, N. Datta, A. Ekert, and A. J. Landahl, "Perfect state transfer in quantum spin networks," *Phys. Rev. Lett.*, vol. 92, 187902, 2004. https://doi.org/10.1103/PhysRevLett.92.187902
13. R. M. Karp, "Reducibility among combinatorial problems," in *Complexity of Computer Computations*. Springer, 1972, pp. 85–103. https://doi.org/10.1007/978-1-4684-2001-2_9
14. A. Lucas, "Ising formulations of many NP problems," *Front. Phys.*, vol. 2, 5, 2014. https://doi.org/10.3389/fphy.2014.00005
15. Z. Tabi *et al.*, "Quantum optimization for the graph coloring problem with space-efficient embedding," *Proc. IEEE QCE*, pp. 56–62, 2020. https://doi.org/10.1109/QCE49297.2020.00018
16. E. Farhi, J. Goldstone, and S. Gutmann, "A quantum approximate optimization algorithm," arXiv:1411.4028, 2014. https://doi.org/10.48550/arXiv.1411.4028
17. IBM Quantum Documentation, "Quantum approximate optimization algorithm." https://quantum.cloud.ibm.com/docs/en/tutorials/quantum-approximate-optimization-algorithm
18. A. Abbas *et al.*, "Challenges and opportunities in quantum optimization," *Nat. Rev. Phys.*, vol. 6, pp. 718–735, 2024. https://doi.org/10.1038/s42254-024-00770-9
19. A. Javadi-Abhari *et al.*, "Quantum computing with Qiskit," arXiv:2405.08810, 2024. https://doi.org/10.48550/arXiv.2405.08810

**Citation:** M. R. Laskar, "Hamiltonian Simulation with Qiskit 2.x," version 1.0.0, 2026. https://github.com/rahaman-quantum/Hamiltonian-Simulation
