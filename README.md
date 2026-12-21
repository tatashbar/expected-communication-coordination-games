# Expected Communication in Coordination Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25105864 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25105865 .

## What this is

A paper (`paper/expected_communication.pdf`, with its LaTeX source `paper/expected_communication.tex`) and the
programs that check its constructions on finite instances, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: five Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer sends private messages to the players of a finite binary-action supermodular game, and the players
coordinate in the least equilibrium. Earlier work counts the distinct messages a designer needs. This paper asks
how many bits must be sent on average: the cost is the Shannon entropy of each player's private message, which is
the expected length of an optimal private code up to one bit.

## What is in the paper

1. Countable characterization (Theorem 1). An outcome law can be approached by finite experiments at a bounded
   entropy cost exactly when it has a countable weak ordered representation at that cost. Such an order can have
   no first active label, and an example shows that this can be needed.
2. Generic bounded cost (Theorem 2). Outside a proper algebraic set of payoff tables, one entropy budget suffices
   for every limiting outcome law at a fixed prior. No dominance state is needed.
3. Sharp rate in a family of exceptional games (Theorem 3). In a game with d levels of coordination constraints,
   the smallest worst-recipient entropy for payoff error eps is 2p log^(d)(1/eps) + O(1), where p is the
   good-state prior and log^(d) the d-fold iterated logarithm; the sum over players is 4p log^(d)(1/eps) + O(1).
   To approximate one fixed optimal outcome law to error eps in total variation, the entropy must instead be of
   order log(1/eps).
4. Renyi entropies (Theorem 4). For each fixed order alpha in (0, 1) the exact coefficient of log(1/eps) is
   r^(d-1)/(1 + r + ... + r^(d-1)) with r = 1 - alpha.

## What is known and is used as such

The game of Theorem 3 and the count of distinct messages are from the sister text, Atashbar (2026), The Value of
Private Message Capacity: Algebraic Criteria and a Hierarchy of Rates (Zenodo), which also gives the open family
of games in which no fixed alphabet suffices. The proofs in this paper do not use the results of that text.
Morris, Oyama and Takahashi (2024) characterize smallest-equilibrium implementation in binary-action supermodular
games and raise the question of the number of types; their own sufficiency proof uses a countable type space with
geometric start times, which has finite entropy, so under their dominance-state condition bounded expected
communication for outcomes with strict slack is already implicit there. The geometric smoothing of Theorem 2 is
close to their construction. What the paper adds is the entropy accounting: the characterization of Theorem 1,
which needs neither strict obedience nor a dominance state; a uniform bound over all limiting laws of a generic
game without a dominance state (Theorem 2); and the sharp Shannon and Renyi rates of Theorems 3 and 4.

## Limits

- Binary actions, finite supermodular games, a fixed prior; the cost is the entropy of the private messages, not
  their mutual information with the state.
- Theorems 3 and 4 are proved for one family of games, and the constants in their O(1) terms are not computed.
- The lower bounds rest on the proofs alone. The programs show that the constructions meet the bounds; the search
  in `check_lower_bound_search.py` covers variants of the construction, not all experiments. No program tests a
  lower bound, Theorem 1 or the lower half of Theorem 4.
- `check_entropy_construction.py` uses eight fixed parameter choices that are not tied to eps, so its entropies
  say nothing about the rates; `check_geometric_compiler.py` computes no entropy. The rates are tested by
  `check_hierarchy_entropy.py` and `check_lower_bound_search.py`.
- For d = 3 and 4 the iterated logarithm stays below 2 at every eps a computer can represent, so the computations
  there show only that the differences stay bounded.
- Generic full rank in Theorem 2 was not tested on random games.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library; probabilities, incentives, least equilibria and
payoff losses are computed in exact rational arithmetic, and entropies are evaluated in floating point. Run every
command from the folder `code/`:

- `python3 -I check_entropy_construction.py` (about 3 to 4.5 minutes): the score claims of Lemma 3 for d = 2, 3,
  and the construction of Section 4 at eight parameter choices, with the exact least equilibrium.
- `python3 -I check_geometric_compiler.py` (under a minute): the polynomial kernel and the geometric start
  times of Theorem 2 for one game.
- `python3 -I check_hierarchy_entropy.py` (about 1 minute): the construction of Section 4 along the schedule of
  the proof, and the order-1/2 Renyi schedule of Theorem 4.
- `python3 -I check_lower_bound_search.py` (about 12 minutes): a search over variants of the construction for
  d = 2, and the constants of the cut bounds of Lemma 3.
- `python3 -I check_generic_geometric.py` (about 16 minutes): the geometric compiler of Theorem 2 on 20 random
  two-player games.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex expected_communication.tex` three times in `paper/`. The reference list is
written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the results and proofs were obtained mainly with Astra 6.2; Claude Fable 5.2 was used for independent checks and
corrections. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Expected Communication in Coordination Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25105864 (all versions); https://github.com/tatashbar/expected-communication-coordination-games.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
