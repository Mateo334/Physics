# Allocca et al.: cat-map quantum kernel (source check)

**Bibliography:** Andrew A. Allocca, Devesh K. Verma, Sriram Ganeshan, Justin H. Wilson, *Universality of stochastic control of quantum chaos with measurement and feedback*, arXiv:2506.10067v2 (HTML version dated 24 February 2026).

**URL and local PDF:** https://arxiv.org/html/2506.10067v2 . Online HTML checked; no local PDF saved/read.

**Verified for this task [From source]:** Main text, “Quantized Chaotic Map”, defines the Arnold cat map by [[2,1],[1,1]] modulo one and hbar=1/(2pi N), and describes a quantum unitary implementation. Supplement I “The Quantum Arnold Cat Map details” discusses its torus quantization. Our implementation explicitly defines an even-N Fresnel matrix and independently checks unitarity and projective Weyl covariance.

**Caveat:** The paper studies stochastic measurement and feedback, which our fixed coarse-grained observational-entropy calculation does not implement. The paper does not source or validate our four-strip coherent-state POVM, initial packet, observational-entropy values, or a KS-entropy correspondence.
