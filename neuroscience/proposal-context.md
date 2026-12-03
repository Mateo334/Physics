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

A generic dissipative rate RNN is not symplectic/Hamiltonian; ring-like population trajectories alone do not imply symplectic geometry. Such structure requires an explicitly suitable model and verified assumptions, not an inference from observed sequences.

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

## Proposal fit check (2026-12-03)

- **Objective/scope:** identify defensible, lab-aligned open questions for a sub-one-page pre-interview PhD proposal, without asserting a fixed PhD plan. User wants to know which questions the lab could plausibly address.
- [From source] Lab homepage https://gonzalocognolab.com/ (read 2026-12-03), sections “Linking connectivity and dynamics in heterogeneous circuits,” “Ultraslow periodic sequences and oscillations,” and “Methods”: explicitly asks how connectivity shapes ordered/disordered responses, how sequences reshape across circuits/functions, and how flexible population codes arise; explicitly says current emphasis is whether ultraslow oscillations/sequences occur in **free foraging and sleep**. Describes rate/spiking models, data analysis and experiment-guiding hypotheses. This is evidence of thematic fit, not access to a particular dataset or a commitment to test an applicant's hypothesis.
- [From source] Nature 2024 Discussion and 2026 Braun preprint (local detailed annotation: `papers/soledad_gonzalo_cogno/sequences.md`, especially lines 82–86, 169–177): MEC sequences observed during wheel/immobility; generating circuit, timescale and functional role not established. Braun trains recurrent models and tests perturbations **in simulation**, including a recording-trained network that may stop progressing after perturbation; it does not perturb living MEC. Plausible proposal direction: **whether sequence organization and perturbation susceptibility change with behavioral state (exploration vs sleep/immobility)**. Controls must distinguish genuine periodic ordered sequences from slow state modulation, locomotion and phase-extraction artifacts; data availability for sleep/free-foraging is unconfirmed.
- [Heuristic] Alternate targeted question: which recurrent-network features generate robust sequences versus stationary or disordered activity across input/state changes? Test in rate/spiking models with prescribed input changes; compare sequence persistence, phase drift and recovery after perturbation, and benchmark against published MEC phenomenology. Mechanism is not established by matching unperturbed trajectories; experimental perturbations are not guaranteed.
- [Unresolved] A proposal **about represented uncertainty** needs an uncertainty manipulation and an independent readout (e.g. ambiguous evidence with decisions/behavior), not merely trial-to-trial MEC variability or sequence irregularity. The public lab description does not confirm such a task/dataset. Avoid making this the default proposal until user or PI identifies one.
- **Checkpoint:** most directly supported immediate proposal is state dependence of ultraslow sequences, phrased as hypothesis and feasible analysis/model plan rather than promised discovery. Next discriminating input: exact invitation/advertisement and any dataset/task Soledad mentioned, plus user's preference between sequence dynamics and uncertainty coding. No novelty search beyond lab homepage and already annotated local papers, no dataset check, no new computation.
