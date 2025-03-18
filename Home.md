# t2g_T0.py - GitHub Wiki Documentation

## Overview
`t2g_T0.py` is a Python script that simulates a **fermionic quantum system** using the Fock space representation. It constructs:
- **Fock space basis states**
- **Annihilation and creation operators**
- **Number operators**
- **Angular momentum & spin operators**
- **Hamiltonians for Coulomb interaction and spin-orbit coupling**
- **Eigenvalue computations and energy plots**

## File Structure
| Section | Description |
|---------|-------------|
| `basisFock(num_modes)` | Constructs the Fock space basis |
| `annihilationFermi(mode, basis)` | Defines the fermionic annihilation operator |
| `creationFermi(mode, basis)` | Defines the fermionic creation operator |
| `Nop, lx, ly, lz, sx, sy, sz` | Constructs quantum operators |
| `HK` | Coulomb interaction Hamiltonian |
| `Hsoc` | Spin-orbit coupling Hamiltonian |
| `Eigenvalue Computation` | Computes energy eigenvalues |
| `Visualization` | Generates energy landscapes |

---

## **1. Constructing the Fock Space Basis**
```python
def basisFock(num_modes):
    basis = []
    for N in range(num_modes+1):
        basis += list(combinations(range(num_modes), N))
    return basis
```
### **Explanation:**
- Generates **all possible fermion occupation states** for `num_modes` orbitals.
- Uses `itertools.combinations()` to construct valid Fock states.
- Example for `basisFock(2)`:
  ```python
  [(), (0,), (1,), (0,1)]
  ```
  - `()` → Empty state
  - `(0,)` → Fermion in mode 0
  - `(1,)` → Fermion in mode 1
  - `(0,1)` → Fermions in both modes

---

## **2. Annihilation and Creation Operators**
### **Annihilation Operator**
```python
def annihilationFermi(mode, basis):
    size = len(basis)
    A = lil_matrix((size, size))
    for i, state in enumerate(basis):
        if mode in state:
            new_state = tuple(x for x in state if x != mode)
            sign = (-1) ** state.index(mode)
            j = basis.index(new_state)
            A[j, i] = sign
    return A
```
#### **Explanation:**
- The **annihilation operator** $c_i$ removes a fermion from mode `i` **only if it exists**.
- The **Pauli exclusion principle** ensures that a mode can either be occupied (1) or empty (0).
- The **sign factor** arises due to the **fermionic anti-commutation relations**:
  $$\{c_i c_j^\dagger \} = \delta_{ij}, \quad \{ c_i c_j \} = \{ c_i^\dagger c_j^\dagger \} = 0$$
  
  - When removing a fermion, swapping it past other occupied states introduces a sign factor $(-1)^p$, where $p$ is the number of fermions preceding it.

### **Creation Operator**
```python
def creationFermi(mode, basis):
    size = len(basis)
    C = lil_matrix((size, size))
    for i, state in enumerate(basis):
        if mode not in state:
            new_state = tuple(sorted(state + (mode,)))
            sign = (-1) ** sum(m < mode for m in state)
            j = basis.index(new_state)
            C[j, i] = sign
    return C
```
#### **Explanation:**
- The **creation operator** $c_i^\dagger$ adds a fermion to mode `i` if it is empty.
- The **sign factor** follows from the **ordering of fermionic modes**, ensuring anti-commutation holds:
  - If mode `i` is inserted **before** other occupied modes, the sign changes accordingly.
  - The sign is computed as $(-1)^p$, where $p$ is the number of existing occupied modes **before** `i`.

### **Initialization of Operators**  

The following lines construct the **annihilation** and **creation** operators for a **6-mode fermionic system**:  

```python
b = basisFock(6)
ayzu, ayzd, azxu, azxd, axyu, axyd = [annihilationFermi(k, b) for k in range(6)]
cyzu, cyzd, czxu, czxd, cxyu, cxyd = [creationFermi(k, b) for k in range(6)]
```
---

## **3. Defining Operators**
- **Number Operators**: Count fermions in each orbital.
```python
nyzu = cyzu * ayzu  # Number operator for orbital component yzu (upper)
nyzd = cyzd * ayzd  # Number operator for orbital component yzd (down)
nyz = nyzu + nyzd   # Total number operator for the nyz orbital

nzxu = czxu * azxu  # Number operator for orbital component zxu (upper)
nzxd = czxd * azxd  # Number operator for orbital component zxd (down)
nzx = nzxu + nzxd   # Total number operator for the nzx orbital

nxyu = cxyu * axyu  # Number operator for orbital component xyu (upper)
nxyd = cxyd * axyd  # Number operator for orbital component xyd (down)
nxy = nxyu + nxyd   # Total number operator for the nxy orbital

Nop = nyz + nzx + nxy  # Total number operator for the system
```
- **Angular Momentum Operators**: Define orbital angular momentum.
```python
lx = 1j * (czxu * axyu + czxd * axyd - cxyu * azxu - cxyd * azxd)  # L_x component
ly = 1j * (cxyu * ayzu + cxyd * ayzd - cyzu * axyu - cyzd * axyd)  # L_y component
lz = 1j * (cyzu * azxu + cyzd * azxd - czxu * ayzu - czxd * ayzd)  # L_z component

```
These components are derived from the fundamental commutation relations of angular momentum:

$$
[L_x, L_y] = i\hbar L_z, \quad [L_y, L_z] = i\hbar L_x, \quad [L_z, L_x] = i\hbar L_y
$$

where $L_x, L_y, L_z$ represent the components of the angular momentum operator.

### **Spin Operators**: Define total spin components.

```python
sx = 0.5*(cyzu*ayzd + cyzd*ayzu + czxu*azxd + czxd*azxu + cxyu*axyd + cxyd*axyu)
sy = -1j*0.5*(cyzu*ayzd - cyzd*ayzu + czxu*azxd - czxd*azxu + cxyu*axyd - cxyd*axyu)
sz = 0.5*(cyzu*ayzu - cyzd*ayzd + czxu*azxu - czxd*azxd + cxyu*axyu - cxyd*axyd)
```

These components satisfy the fundamental **SU(2) spin algebra**:

$$
[S_x, S_y] = i S_z, \quad [S_y, S_z] = i S_x, \quad [S_z, S_x] = i S_y
$$

ensuring proper quantum mechanical behavior of the spin operators.


---

## **4. Defining the Hamiltonians**
### **Coulomb Interaction Hamiltonian**
```python
U = 2.5
J = 0.2
HK = (U*(nyzu*nyzd + nzxu*nzxd + nxyu*nxyd) +
      (U-2*J)*(nyzu*nzxd + nyzu*nxyd + nzxu*nyzd + nzxu*nxyd + nxyu*nyzd + nxyu*nzxd) + 
      (U-3*J)*(nyzu*nzxu + nyzd*nzxd + nyzu*nxyu + nyzd*nxyd + nzxu*nxyu + nzxd*nxyd))
```
### **Spin-Orbit Coupling Hamiltonian**
```python
lb = 0.5
Hsoc = 0.5*lb * (cyzu*(1j*azxu - axyd) -
                 cyzd*(1j*azxd - axyu) -
                 czxu*(1j*ayzu - 1j*axyd) +
                 czxd*(1j*ayzd + 1j*axyu) +
                 cxyu*(ayzd - 1j*azxd) -
                 cxyd*(ayzu + 1j*azxu))
```
- `HK`: Models **electron-electron interactions**.
- `Hsoc`: Models **spin-orbit coupling effects**.

---

## **5. Computing Eigenvalues & Visualization**
```python
size_grid = 101
Qmax = 1.2
Qx, Qy = np.meshgrid(*(np.linspace(-Qmax,Qmax,size_grid),)*2)

for N in range(1,6):
    emap = np.zeros((size_grid,size_grid))
    for i in range(size_grid):
        for j in range(size_grid):
            emap[i,j] = np.linalg.eigvalsh((HK + Hsoc)[N,N].toarray())[0]
    emap -= np.min(emap)
    np.savetxt(f"PaperFigs/T0data/{N}N_{10*lb}SOC_lowee.txt", np.array((Qx,Qy,emap)).reshape((3,emap.shape[0]*emap.shape[1])).T)
```
- **Computes eigenvalues** of the Hamiltonian over a grid.

```python
fig, ax = plt.subplots()
plotable = ax.pcolormesh(Qx, Qy, emap, cmap='turbo', shading='gouraud')
ax.set_xlabel(r"$Q^\theta$")
ax.set_ylabel(r"$Q^\phi$")
plt.colorbar(plotable)
```
- **Plots the energy landscape.**

---