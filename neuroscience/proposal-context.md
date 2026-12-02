# PhD proposal: Soledad Gonzalo Cogno

## Scope and checkpoint (2026-12-02)

- The user is developing a PhD project proposal for **Soledad Gonzalo Cogno**, not the Zhou research statement in QM. No proposal draft or final project question has been selected.
- Current focus: **how brains represent uncertainty**, and neural models with meaningful entropy measures. User motivation: uncertainty can now be probed biologically. The specific experiment/paper and measured observable remain unspecified.
- [Unresolved] Next step: identify that experiment and its observable (spikes, population trajectories, decoded posterior, behavior/confidence), then choose a model and a prediction distinguishing competing mechanisms. No novelty or feasibility assessment has been completed.

## Candidate models and essential distinctions

[Heuristic] Options discussed, not selected or validated:

1. **Probabilistic population codes:** population activity parametrizes a distribution over a task variable. Quantify decoded posterior entropy. Decoder uncertainty can arise from undersampling or model error and need not equal the animal's uncertainty.
2. **Neural sampling networks:** activity trajectories sample candidate interpretations. Separate represented posterior entropy from sampling speed, temporal correlations and entropy rate. The same stationary distribution can arise from different dynamics.
3. **Stochastic attractor networks:** useful for spatial or directional representations. Distinguish an instantaneous broad bump, a narrow bump sampling across positions, and unrelated noisy drift. Attractor occupancy is not automatically a posterior belief.
4. **Maximum-entropy/Ising models:** describe population spike-pattern distributions and their Shannon entropy. High activity entropy is not evidence of high represented uncertainty or useful information.

For discrete position bins, posterior entropy is minus the sum of probability times log probability. Fix bins and log base across comparisons. Continuous differential entropy depends on coordinates/units. Do not equate any of these measures with KS entropy or thermodynamic entropy production.

[Heuristic] Candidate question: **Does uncertainty appear in the shape of the population representation, in its temporal fluctuations, or both, and which predicts behavior?** A possible starting model is a stochastic recurrent network representing a spatial variable. No implementation or computation performed.

## Literature discussed and evidence limits

- **Schuecker, Goedeke & Helias (2018), Optimal Sequence Memory in Driven Random Networks**, PRX 8, 041029. https://doi.org/10.1103/PhysRevX.8.041029
  - [From source] Publisher abstract and popular summary read: time-varying input suppresses chaos; a locally expansive but long-time nonchaotic regime optimizes their sequence-memory measure. Optimal memory need not occur at the chaos transition.
  - Full derivation and precise memory-capacity definition were **not checked**. Remembering external input sequences is distinct from autonomously generating neuronal sequences. No local PDF downloaded.
- **Orbán et al. (2016), Neural Variability and Sampling-Based Probabilistic Representations in the Visual Cortex**, Neuron 92, 530–543. https://doi.org/10.1016/j.neuron.2016.09.038
  - [From source, preliminary] Search-accessible abstract/text supports sampling as a hypothesis linking perceptual uncertainty to neural variability. Full source and circuit implementation were not independently reviewed in this session. Not evidence of a uniquely established biological mechanism.
- Existing source-grounded context: [slow sequences](papers/soledad_gonzalo_cogno/sequences.md) and [population coding and model uncertainty](papers/soledad_gonzalo_cogno/population_coding_and_uncertainty.md).
  - The slow-sequence annotations distinguish experimental sequence observations from proposed mechanisms and memory functions. Neither a ring-like trajectory nor slow activity establishes chaos or a causal memory role.
  - Simmonds et al. concerns uncertainty in scientific models, not a neural model of represented uncertainty; do not conflate these topics.
- Broad open-problem discussion was a selective synthesis, not a consensus ranking. A current perspective consulted was Gao (2026), https://doi.org/10.3389/fnsys.2026.1818506, especially structure–function and concluding sections. Other themes discussed included biological credit assignment, continual learning, circuit-to-function inference, distributed computation and distinguishing mechanisms by perturbation.

## Current status

Proposal direction remains exploratory. No new scientific result, proof, simulation, biological measurement or validated project novelty is claimed. The next discriminating input is the user's intended biological uncertainty measurement; do not silently substitute generic activity variability for it.
