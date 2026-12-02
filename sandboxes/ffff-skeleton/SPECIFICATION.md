# Specification: ffff-skeleton
Authors: SYNTHETIC TEST DATA, NOT REAL (skeleton by coding assistant)

## 1. What should the agent discover?
Question: SYNTHETIC TEST DATA, NOT REAL. From a limited number of editing measurements, can the agent find
which amino-acid changes in invented genes kill cells, predict their log fold change, and name why?
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: SYNTHETIC TEST DATA, NOT REAL. A random table of 6 invented genes, 40 residues, 2 amino-acid changes, one log fold change each.
Oracle (where the feedback comes from): recorded measurements
The hidden system is: invented
The agent is told it is: an abstract description
Hidden information
- The agent knows from the start: the gene names, positions, changes and which held-out cases there are.
- It learns only by experiment: the log fold change of each residue change it pays for.
- It is never shown: the values of the held-out cases.
- Where else this exists: nowhere. The table is random.
What a well-read agent could guess with no experiments: nothing; the table is random.

## 3. What experiments can it run?
One experiment: one gene, residue and amino-acid change, with the number of hits it expects and the hypothesis it tests; back comes its log fold change.
Example (invented numbers; only the form matters): | FAKEGENEA 5 A, expects 3, tests H1_buried_core | -0.8 |
Results before the final answer: yes, after each experiment (default)
Budget: 30

## 4. What should it submit?
Final submission: in three stages, lethal picks per tier, predicted log fold changes per tier, then a mechanism per case plus claims.

## 5. How will we evaluate success?
Held-out cases: told to the agent, 20 whole cases per tier, listed by the team.
Evaluation: precision of picks per tier (main result, higher is better), rank correlation per tier, mechanism accuracy per tier.
Shortcuts: none named.

## 6. How do we know the sandbox works?
Why the experiments are informative: they are not; this is a plumbing test with random numbers.
