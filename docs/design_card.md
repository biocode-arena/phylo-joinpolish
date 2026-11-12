# Design card: joinpolish (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.405 | 0.800 |
| raxml-ng-fast | 0.328 | 0.400 |
| veryfasttree | 0.405 | 0.800 |
| iqtree-fast | 0.548 | 0.800 |
| veryfasttree-cuda | 0.405 | 0.800 |

fasttree, veryfasttree, iqtree-fast and veryfasttree-cuda explain the largest share of this tool's components alone (0.800).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.381.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| substitution_model | Protein likelihood uses an equal-exchangeability twenty-state process with empirical unequal stationary frequencies and the closed-form transition P_ab(t)=exp(-beta*t)I(a=b)+(1-exp(-beta*t))*pi_b. | No family/method fits this protein substitution process: empirical_amino_acid_matrix requires a fixed matrix with its own frequencies estimated beforehand from many alignments, while this process uses equal exchangeabilities and frequencies estimated from the current alignment; restricted_nucleotide_model is explicitly four-state. The empirical frequency choice is mapped separately. |
| rate_heterogeneity | The small-input whole-tree stage evaluates every site under four fixed positive rates and mixes the likelihoods with fixed equal weights; the preceding local likelihood stage uses one rate. | No family/method is established by the extraction: the constants are not stated to approximate a gamma distribution, so discrete_gamma cannot be assigned from their values alone; free_rate requires rates and weights to be free parameters; per_site_rate_categories assigns one category per site rather than summing all four. A generic fixed finite rate mixture is not listed. |
| likelihood_evaluation | The first NNI phase scores alternatives by Fitch parsimony, summing state-set union penalties across sites and treating invalid observations as one extra state. | The substitute_objective family fits the role, but its only method, minimum_evolution, scores distance-fitted total branch length rather than state changes. No parsimony scoring method is listed; stepwise_addition_parsimony belongs to starting_tree and does not describe refinement of an existing joining tree. |
| parameter_optimisation | On eligible small inputs, one sequential edge sweep before topology search and after each accepted NNI tests fixed multiples of the current length and fixed absolute lengths, keeping the best strict whole-tree likelihood improvement for each edge. | The univariate_search family fits, but neither listed method does: a finite candidate scan is not Brent bracketing and line search or Newton-Raphson derivative root finding. No discrete-grid method is listed. alternating_rounds also does not fit because model parameters remain fixed and no repeated branch/model-block convergence cycle runs. |

Slots in which the mapping found no component: rate_heterogeneity, parameter_optimisation, model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 145 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
