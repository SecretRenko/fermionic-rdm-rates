# Approximate Schmidt ranks at fixed fermionic marginals

**SecretRenko · Research note v0.1 · AI-assisted derivation, writing and code**

This working draft is open to correction. It has not been peer reviewed. Priority has not been established.

How much can the cost of a wavefunction approximation vary when all fermionic reduced density matrices through a prescribed order are fixed exactly? We study a family of four-spin singlet blocks. Each cut splits every block into two pairs. A single state must handle all cuts, with a separate matrix approximation allowed for each cut.

The proposed result combines two features. For every sublinear marginal order at least three, two real pure states in the same prescribed fiber attain opposite asymptotic rank extrema, uniformly over the cuts in the respective directions. For a normalized dyadic error model, both rates persist at their critical grid spacings. The [statement and proof](proof.md) give the quantifiers, construction and endpoint estimates.

| Optimization over states in the fiber | Ordinary rate in bits per block | Last grid parameter retaining this rate |
|---|---:|---:|
| Minimize the largest cut cost | 4/3 | 2/3 |
| Maximize the smallest cut cost | 1 + (log₂ 3)/2 | 1/2 + (log₂ 3)/4 |

The arithmetic rates above those parameters vanish in the specified coupled basis. The grid permits a free correction of unrestricted magnitude. These rates quantify a particular approximation problem. No inference about molecular binding energies, unrestricted tensor networks or state preparation times follows.

## Relation to prior work

The individual numbers and general methods have antecedents. The contribution to check is simultaneous attainability under **the same exact growing-order fermionic data**, together with the critical-grid statements.

* [Higuchi and Sudbery](https://arxiv.org/abs/quant-ph/0005013) give the four-qubit state with the upper single-block entropy.
* [Słomczyński and Szymusiak](https://arxiv.org/abs/1402.0375) cover the regular hexagon measurement underlying the lower single-block average. [Damgård et al.](https://arxiv.org/abs/quant-ph/0612014) give a general route from conditional entropy bounds to smooth min-entropy. These results account for much of the ordinary converse.
* [Knill and Laflamme](https://arxiv.org/abs/quant-ph/9604034) and [Ocko et al.](https://arxiv.org/abs/1010.2717) provide background on error detection and fermionic marginal nonuniqueness.
* The determinant argument adapts the minor method of [OpenAI, Arithmetic tensor geometry, Theorem 2.1](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf). The grid convention here is defined in the proof. The ordinary rank results use no arithmetic theorem.

## Finite checks

Run with Python 3.10 or newer, standard library only, assertions enabled.

~~~sh
python3 check_rates.py
python3 check_codes.py
~~~

The first script checks four-spin identities, small affine valence-bond sums and chirality. The second checks examples of graph-state error detection and code moments. They test ingredients only. Neither script establishes asymptotic optimality or priority.
