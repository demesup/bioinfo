# Lab 11 - Transition Probabilities and Markov Chains

Bioinformatics lab, 11.12.2026 (Prof. Paul Gagniuc)

## Part 1. Transition probabilities of a DNA sequence

### Task

1. The app takes a sequence of **10 to 15 letters** (A, T, G, C). It can be typed by hand or generated at random.
2. Build the **4 × 4 count matrix**. Rows are the current letter (from), columns are the next letter (to), in the order A, T, G, C.
3. Go through the sequence and count every **transition** (every pair of neighbouring letters).
4. Turn the counts into **transition probabilities** (a second 4 × 4 matrix).

### Example from the board

$$
S = \text{ATTCGAATCCATTAG} \quad (15 \text{ letters} \Rightarrow 14 \text{ transitions})
$$

Pairs: AT, TT, TC, CG, GA, AA, AT, TC, CC, CA, AT, TT, TA, AG

**Count matrix**

| from \ to | A | T | G | C | total $N$ |
|---|---|---|---|---|---|
| **A** | 1 | 3 | 1 | 0 | 5 |
| **T** | 1 | 2 | 0 | 2 | 5 |
| **G** | 1 | 0 | 0 | 0 | 1 |
| **C** | 1 | 0 | 1 | 1 | 3 |

### Transition probability

Each count is divided by its row total:

$$
P(f \to t) = \frac{\text{count}(f \to t)}{N(f)}
$$

$N(f)$ is how many times letter $f$ is followed by any letter.

**Transition probability matrix**

| from \ to | A | T | G | C | row sum |
|---|---|---|---|---|---|
| **A** | 0.2 | 0.6 | 0.2 | 0 | 1 |
| **T** | 0.2 | 0.4 | 0 | 0.4 | 1 |
| **G** | 1 | 0 | 0 | 0 | 1 |
| **C** | 0.33 | 0 | 0.33 | 0.33 | 1 |

## Part 2. Is it a stochastic machine?

Stochastic means random. A machine (state diagram) is stochastic when from every state the next state is chosen by chance. As a matrix:

$$
0 \le P(i \to j) \le 1 \qquad \text{and} \qquad \sum_{j} P(i \to j) = 1 \ \text{for every row } i
$$

Each diagram from the board is written as a 2 × 2 matrix.

**Machine 1:** A always goes to B, and B has no way out.

| | A | B |
|---|---|---|
| **A** | 0 | 1 |
| **B** | 0 | 0 |

Row B adds up to 0, so this is **not stochastic**.

**Machine 2:** A always goes to B, and B always goes back to A.

| | A | B |
|---|---|---|
| **A** | 0 | 1 |
| **B** | 1 | 0 |

The rows add up to 1, but every step is fixed, so there is **no randomness**.

**Machine 3:** A always goes to B. From B the machine stays in B or goes back to A, 50/50.

| | A | B |
|---|---|---|
| **A** | 0 | 1 |
| **B** | 0.5 | 0.5 |

This one is **stochastic**. In class this was the one named as stochastic.

**Machine 4:** from every state the machine stays or switches, 50/50.

| | A | B |
|---|---|---|
| **A** | 0.5 | 0.5 |
| **B** | 0.5 | 0.5 |

Every row adds up to 1 and the choice is random.

> Question for the professor: by the row rule, machine 4 is also stochastic. Is the rule "every row adds up to 1", or something more?

## Part 3. A stochastic machine with 3 states (A, B, C)

**Task:** draw a diagram with 3 states and make it stochastic.

Example from the board:

| | A | B | C |
|---|---|---|---|
| **A** | 0.33 | 0.33 | 0.33 |
| **B** | 0 | 0 | 1 |
| **C** | 0.5 | 0.5 | 0 |

- A can go to A, B or C, each with the same chance.
- B always goes to C.
- C goes to A or B, 50/50.

Note: $0.33 + 0.33 + 0.33 = 0.99$. To make the row exactly 1, use $\frac{1}{3}$ each, or 0.33, 0.33, 0.34.

## Part 4. A stochastic machine with 4 states (A, B, C, D)

**Task:** draw a diagram with 4 states, write its transition matrix, and make sure **one state has 3 arrows going out**. The matrix can be given by hand or generated at random.

Example from the board:

| | A | B | C | D | row sum |
|---|---|---|---|---|---|
| **A** | 0.6 | 0.2 | 0.2 | 0 | 1 |
| **B** | 0 | 0.2 | 0.8 | 0 | 1 |
| **C** | 0.5 | 0 | 0 | 0.5 | 1 |
| **D** | 0.5 | 0.5 | 0 | 0 | 1 |

A has 3 arrows going out: A → A (0.6), A → B (0.2), A → C (0.2).

## Part 5. Where is the machine after $n$ steps? (Markov chain)

We can't know exactly which state the machine will be in after $n$ steps, because every jump is random. But we can calculate the **probability of being in each state** after every step. This is a Markov chain.

### Initial vector

To start the machine we need an initial vector with **4 components**, one for each state. If we start from A, we are in A for sure:

$$
\pi_0 = (1,\ 0,\ 0,\ 0)
$$

Starting from B would be $(0, 1, 0, 0)$, and so on.

### One step

$$
\pi_{n+1} = \pi_n \cdot P \qquad\Rightarrow\qquad \pi_n = \pi_0 \cdot P^{\,n}
$$

One component at a time:

$$
\pi_{n+1}(j) = \sum_{i} \pi_n(i) \cdot P(i \to j)
$$

In words: the chance to be in state $j$ next = the sum, over every state $i$, of (the chance to be in $i$ now) × (the chance to jump from $i$ to $j$).

### Example: board matrix, start from A

**Step 1**

$$
\begin{aligned}
P_1(A) &= 1 \cdot 0.6 + 0 \cdot 0 + 0 \cdot 0.5 + 0 \cdot 0.5 = 0.6 \\
P_1(B) &= 1 \cdot 0.2 + 0 \cdot 0.2 + 0 \cdot 0 + 0 \cdot 0.5 = 0.2 \\
P_1(C) &= 1 \cdot 0.2 + 0 \cdot 0.8 + 0 \cdot 0 + 0 \cdot 0 = 0.2 \\
P_1(D) &= 1 \cdot 0 + 0 \cdot 0 + 0 \cdot 0.5 + 0 \cdot 0 = 0
\end{aligned}
$$

$$
\pi_1 = (0.6,\ 0.2,\ 0.2,\ 0)
$$

**Step 2**

$$
\begin{aligned}
P_2(A) &= 0.6 \cdot 0.6 + 0.2 \cdot 0 + 0.2 \cdot 0.5 + 0 \cdot 0.5 = 0.46 \\
P_2(B) &= 0.6 \cdot 0.2 + 0.2 \cdot 0.2 + 0.2 \cdot 0 + 0 \cdot 0.5 = 0.16 \\
P_2(C) &= 0.6 \cdot 0.2 + 0.2 \cdot 0.8 + 0.2 \cdot 0 + 0 \cdot 0 = 0.28 \\
P_2(D) &= 0.6 \cdot 0 + 0.2 \cdot 0 + 0.2 \cdot 0.5 + 0 \cdot 0 = 0.10
\end{aligned}
$$

$$
\pi_2 = (0.46,\ 0.16,\ 0.28,\ 0.10)
$$

**Following steps**

| step $n$ | P(A) | P(B) | P(C) | P(D) | sum |
|---|---|---|---|---|---|
| 0 | 1 | 0 | 0 | 0 | 1 |
| 1 | 0.6 | 0.2 | 0.2 | 0 | 1 |
| 2 | 0.46 | 0.16 | 0.28 | 0.10 | 1 |
| 3 | 0.466 | 0.174 | 0.22 | 0.14 | 1 |
| 4 | 0.4596 | 0.198 | 0.2324 | 0.11 | 1 |
| 5 | 0.4470 | 0.1865 | 0.2503 | 0.1162 | 1 |
| 10 | 0.4515 | 0.1882 | 0.2400 | 0.1203 | 1 |
| 40 | 0.451 | 0.188 | 0.241 | 0.120 | 1 |

The sum is always 1, because the machine is always in exactly one of the 4 states.

After about 40 steps the vector stops changing, at about $(0.451,\ 0.188,\ 0.241,\ 0.120)$. This is the long-run (stationary) behaviour: the machine spends about 45% of its time in A, 19% in B, 24% in C and 12% in D. Starting from B, C or D ends at the same numbers.

## What the app has to do (summary)

1. Input a sequence of 10 to 15 letters (by hand or random).
2. Count the transitions in a 4 × 4 matrix (A, T, G, C).
3. Compute the transition probability matrix (count / row total) and check that every row adds up to 1.
4. Draw the state diagram (states = circles, transitions = arrows with probabilities).
5. Check whether a machine is stochastic (2-state examples, a 3-state machine).
6. A 4-state machine where one state has 3 arrows going out, given by hand or generated at random.
7. From an initial vector (start in A: $(1, 0, 0, 0)$), compute the probability of each state after $n$ steps with $\pi_{n+1} = \pi_n \cdot P$.
