# What the observations establish

Three ingredients have precedents. These are Ramsey probes of interactions, cancellation of a common phase in correlations and measurements of three-spin observables. The [square construction](../science/square.md) combines them in a discrimination problem. With an unobserved common phase, perfect filling conceals the sign from the entire image. An early vacancy can reveal the sign even when the two maps still agree on every individual spin and pair.

## The closest measurements

- [Hollerith et al., Fig. 3](https://arxiv.org/abs/2110.10125) measured connected three-spin correlations in a Rydberg-dressed array and compared them with predictions using parameters from pair measurements. Here even exact pair marginals at every analyzer angle leave the two candidates tied. Since their lower moments agree, the difference in third moments is also a difference in third cumulants.
- [Mukherjee, Killian and Hazzard](https://arxiv.org/abs/1511.08856) connect many-body Ramsey dynamics to Rydberg-dressed interactions. Our observable is a final binary image at a fixed interaction duration. We ask what becomes identifiable when a dark site has more than one possible cause.
- [Hainzer et al.](https://arxiv.org/abs/2203.12656) use multiple qubits for correlation spectroscopy in the presence of common phase noise. The same cancellation of a shared phase explains why an exchange survives here. The unknowns in our [inverse](../science/reconstruction.md) include pair interactions, initial occupancy and later survival.

## Forward calculation and controls

- [Foss-Feig et al., Sec. 2.2](https://arxiv.org/abs/1306.0172) derive equal-time Ising correlations on arbitrary lattices. A product of spectator factors appears in our calculation. Conditioning on a bright third site changes one of those factors and gives the ratio used for reconstruction.
- [Levine et al.](https://arxiv.org/abs/1908.06101) use two pulses with a phase change to implement a blockade gate. A [related calculation](https://github.com/GoGoKo699/Parallel-Rydberg-Phase-Crosstalk/blob/6cb30f63f0f4f7b12da8f360b3ceebd251e1d2bf/science/pulses.md) develops the same convention for a different target. The [present sequence](../science/experiment.md) tunes the conditional phase to π/3 and assigns opposite signs to bonds meeting at a site. The resulting local phase cancels even with missing partners.

## Other access to the Hamiltonian

[Guo et al.](https://arxiv.org/abs/2408.03801) infer long-range couplings in an ion system using observables at multiple evolution times. [Simard et al.](https://arxiv.org/abs/2412.12019) use ground-state correlations and graph neural networks for Rydberg interactions. [Gong et al.](https://arxiv.org/abs/2610.06709) address Hamiltonian learning with restricted control, including global rotations. Those measurement resources and Hamiltonian classes differ from a single duration, unknown load, diagonal pair gate and discarded analyzer phase. The [finite-image bounds](../science/rates.md) apply only with the stated access.

## Starting point and records

Daniel A. Steck, [*Quantum and Atom Optics*](https://atomoptics-nas.uoregon.edu/~dsteck/teaching/quantum-optics/quantum-optics-notes.pdf), revision 0.16.11, is the [learning route](../learning/README.md)'s starting point. The [bridge](../learning/bridge.md) identifies the equations used from the notes and derives the additional step for a common random phase.

The [structured bibliography](works.json) gives titles, authors or repository, links and each source's role. Years for arXiv records refer to first posting. These comparisons identify the scope of the claims. They do not establish historical priority.
