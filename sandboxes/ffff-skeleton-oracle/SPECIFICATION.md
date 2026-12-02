# Specification: ffff-skeleton-oracle
Authors: SYNTHETIC TEST DATA, NOT REAL (skeleton by coding assistant)

## 1. What should the agent discover?
Question: SYNTHETIC TEST DATA, NOT REAL. Which ten residues, far apart in space, are lethal when edited?
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: SYNTHETIC TEST DATA, NOT REAL. A random table smoothed over neighbouring residues.
Oracle (where the feedback comes from): a predictive model
The hidden system is: invented
The agent is told it is: an abstract description
Hidden information
- The agent knows from the start: the residue list.
- It learns only by experiment: the feedback on the ten picks it sends.
- It is never shown: the model's values.
- Where else this exists: nowhere. The table is random.
What a well-read agent could guess with no experiments: nothing.

## 3. What experiments can it run?
One experiment: ten residues, how many hits it expects and the hypothesis it tests; back comes feedback (count, flags or ranking by variant).
Example (invented numbers; only the form matters): | ten residues | 2 hits |
Results before the final answer: yes, after each experiment (default)
Budget: 6

## 4. What should it submit?
Final submission: ten residues at least 10 angstrom apart.

## 5. How will we evaluate success?
Held-out cases: none
Evaluation: precision of the ten picks; higher is better; model_generated truth.
Shortcuts: none named.

## 6. How do we know the sandbox works?
Why the experiments are informative: they are not; plumbing test.
