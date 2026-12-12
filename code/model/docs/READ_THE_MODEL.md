# Reading the housing and fertility model

A childless renter is 26 and has zero financial wealth. If a child arrives this period, the household wants more space. **Does that make buying more likely?**

Write down a prediction. Open [the line that values renting](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L383). The zero in `vals[0]` stands for renting. Just below, [the loop over `tn`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L387) considers buying two, four, six, eight or ten rooms. The renter can also choose the size of the rental. **Wanting more space and wanting to own are different decisions.**

By the end you will be able to trace the household's decisions into aggregate births and housing demand, explain which equation determines the price, and follow a change in that price through time.

**Start with [part 1](#1-read-a-household).** Give it 15 minutes. Stop when you can explain the two probability rows and balance the renter's budget.

In the HTML edition, a source link opens the file at the line under discussion. Select the path to see where the file lives. **Close** returns you to the passage, and **Contents** moves between lessons. You can work through the guide offline. Running the optional Python exercises requires the original archive on Tommaso's Mac.

<details>
<summary>What should I be able to explain after each sitting?</summary>

| Sitting | What to do with the code | What you should be able to explain without notes |
|---|---|---|
| [1. Read a household](#1-read-a-household) | Read two probability rows and a budget | Why two households with the same wealth and income can make different housing choices |
| [2. Rebuild the decision](#2-rebuild-the-decision) | Work from next period's values to today's attempt probability | How the program solves a discrete and continuous choice problem |
| [3. Move the population](#3-move-the-population) | Reconstruct a first-birth rate and follow a fraction of a household | Why a policy function and a population average can move differently |
| [4. Find the equilibrium](#4-find-the-equilibrium) | Trace the price search, then the calibration objective | Which unknown each equation determines and what a good fit can establish |
| [5. Read a transition](#5-read-a-transition) | Follow the December launch file into the dated solver | How anticipated prices affect current behavior and how inherited cohorts constrain the path |
| [6. Take the controls](#6-take-the-controls) | Repeat the exercise at a new state and diagnose mistakes | How to investigate a result or propose a model change |

</details>

## 1. Read a household

### Open the right Python file

<details>
<summary>Optional setup to reproduce the exercises in Python on this Mac</summary>

Paste the following block into a terminal. It selects an existing Python 3.13 environment with NumPy. Leave the terminal open for later exercises. The two teaching scripts require Python 3.11 or later. They read saved arrays without solving the model or changing the stored solution.

```sh
cd /Users/tommasodesanto/Desktop/Projects/Fertility/Fertility_Spring26
PY="$PWD/output/model/publication_refactor_20260929/local_env_v1/venv313/bin/python"
"$PY" code/model/tools/read_household.py
```

The last command prints the two housing probability rows, the renter budgets and a first-birth rate. If you are reading offline, follow the same quantities in the tables below.

</details>

The example uses an occupied state from the [October 5 stationary case](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/input_contract.json) that goes with the default local command. It is a [provisional search point](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/PROVISIONAL_STATUS.json), called Estate A, chain 11. I chose it because we have the inputs, the exact code and the saved household arrays together. Its numerical answers belong to this example. For the December experiments, keep the method and check the [different inputs, accounting and solver](#5-read-a-transition).

**Prove which copy runs.** Open [the outer runner, lines 14–42](../run_model.py#L14). On the default path `subprocess.run` launches a second Python process and returns. Consequently, the import of `production.workflow` below the return belongs to the other preset. Follow [`ESTATE_RUNNER`](../tools/frontend_runtime.py#L15) into [the inner runner, lines 6–28](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/run_model.py#L6). Its `sys.path.insert(0, ...)` puts a particular directory first in Python's search. That is how `from model.workflow import run_stationary` selects the model inside the October review bundle. A global search for `household.py` cannot tell you that.

For now skip the output machinery. Open [`engine/equilibrium.py`, lines 640–658](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/equilibrium.py#L640). This is the shortest useful statement of the computation **at one trial house price**. Read this shortened excerpt alongside them. The ellipses stand for arguments, so skip this block when running the exercises.

```python
r = P.user_cost_rate * p
V, c_pol, hR_pol, bp_pol, tc, tp, lp_j, fp, fv, btime = solve_bellman_full_markov_income(...)
g, stats = forward_distribution_markov_income(..., tenure_probs=tp, ...)
sol = pack_solution_markov_income(...)
```

The first call asks what a household **would do** in each state. It starts at the last age because the value of saving today depends on tomorrow's choices. The second call asks **how many households reach each state**. It starts with young entrants. The third collects objects for reporting. If you are explaining a puzzling average, keep the first two questions separate.

**Read the Python as a set of handoffs.** `P` is an object with named attributes. It carries settings such as `P.beta`. `SD` holds quantities prepared once for reuse across states. If you encounter `solver.solve_markov_income_at_prices`, [`solver.py`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/solver.py#L5) imports that function from `equilibrium.py`. Follow the import to the definition.

Find the sixth item in [the Bellman return tuple](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1093). Python assigns it to `tp` by position. Then `tenure_probs=tp` passes it by name to the forward calculation. In part 3 you will trace a second way that data travel between the same functions.

### Read one subscript out loud

Open [`household.py` where `V` is allocated](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L765) and [where the birth probability axes are named](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1085). A state is an address in an array. The saved value array has shape `(120, 6, 1, 17, 9, 4, 4)`. At an admissible state, this is expected lifetime utility at the start of the period. When trying is feasible, this value includes the option to try, before the household learns its fertility taste shock. At later ages there is no fertility decision.

| Position in `s = (46, 0, 0, 2, 4, 0, 0)` | Meaning at the start of this period | How to decode it |
|---|---|---|
| `46` | Net financial wealth $b$ | `b_grid[46] = 0`. Negative values denote debt. The house is recorded separately. |
| `0` | Inherited tenure and owned size | Renter. Codes 1 through 5 own 2, 4, 6, 8 and 10 rooms. Read `H_own[ten-1]` only for an owner. |
| `0` | Location | One market. This dimension remains in the arrays. There is no sorting across cities in this case. |
| `2` | Age index $j$ | Python starts at zero. The period begins at $18+4j=26$. The next begins at 30. |
| `4` | Earnings state | `z_grid[4]` is about 0.778. Multiply the working-age income profile by this factor. |
| `0, 0` | Children ever born $n$ and currently at home $m$ | A first birth takes $(0,0)$ to $(1,1)$. A subsequent departure can take $(1,1)$ to $(1,0)$. |

Only $0\leq m\leq n\leq3$ is meaningful here. Python allocates a rectangle for convenience. A stored number in a cell with $m>n$ has no economic interpretation. Even an admissible cell can have zero mass.

**Before looking at the two rows, predict the shape of `tp[s]`.** If you want to reproduce them in the terminal from part 1, start Python with `"$PY"` and run the following lines. [`read_array`](../tools/read_household.py#L40) translates a field name into the numbered array in the saved archive using [the metadata](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/metadata.json). You only need one large array at a time.

```python
import sys
sys.path.insert(0, "code/model/tools")
from read_household import load_case, read_array
meta, archive = load_case()
s = (46, 0, 0, 2, 4, 0, 0)
newborn = s[:-2] + (1, 1)
tp = read_array(meta, archive, "solution", "tenure_probs")
print(tp.shape, tp[s], tp[newborn])
print(tp[s][1:].sum(), tp[newborn][1:].sum())
del tp
```

The answer is `(6,)`. One entry for renting and five for owning survive the indexing. `s[:-2]` keeps the first five indices. Adding `(1, 1)` appends two new indices. `tp[s]` leaves the eighth axis open. That last axis gives the probability of **each destination** conditional on the family outcome. `[1:]` skips renting. For a renter this sum is the probability of buying. For an owner it would include keeping the same house. If you ran the exercise, use `exit()` to return to the shell.

| Outcome this period | Rent | Buy 2 rooms | Buy 4 | Buy 6 | Buy 8 or 10 | Buy any size |
|---|---:|---:|---:|---:|---:|---:|
| No birth | 57.379% | 6.016% | 27.836% | 8.763% | 0.006% | **42.621%** |
| First birth | 86.925% | 0% | 0.228% | 12.843% | 0.003% | **13.075%** |

Look back at [the line that divides each weight by their sum](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L434). The last subscript `tn` is the housing choice **today**. The earlier subscript `to` is the tenure brought into the period. Hold `to=0` as you read across each row. The last column of the table adds up five entries in the array.

The probability of buying **six rooms rises**. Most of the decline in ownership comes from the four-room alternative. The two-room alternative disappears. The household can also rent six rooms. This is a comparison of two outcomes for the same starting state at the same prices. It does not measure the causal effect of a birth in observed data, or even the average difference between parents and nonparents in the model.

### A budget you can check on paper

For the moment, force the household to keep renting. It still chooses saving and rooms optimally within that option. Look at [`income_at_state`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/shared.py#L114), [`Rv = Rg * b + yj`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L295) and [the allocation after saving](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L761). Let $R$ be the gross return over four years, $y$ disposable period income, $r$ rent per room for the period, $c$ other consumption and $b'$ next period's net financial wealth. Here $b=0$, $y=2.695$ and $r=0.136$ in model units. Transfers are zero in this example.

$$
c+r h+b'=Rb+y.
$$

| Conditional on renting | $c$ | Rented rooms $h$ | $b'$ | Spending plus saving |
|---|---:|---:|---:|---:|
| No birth | 1.727 | 4.620 | 0.340 | 2.695 |
| First birth | 1.561 | 6.000 | 0.317 | 2.695 |

The extra rent comes from both consumption and saving. Multiply the extra 1.380 rooms by the unit rent. You get about 0.188, close to the decline in consumption plus the decline in saving. The script uses unrounded inputs. It also checks each budget.

**Why does rental demand stop at six?** The household gets utility from rooms above a requirement $\bar h_m$. The first child raises that requirement from zero to 2.588. It changes usable housing services without creating a separate cash fee. The renter divides the resources left after saving and the required rooms between consumption and extra rooms. With consumption share $\alpha=0.733$, the unconstrained choice is

$$
h^*=\bar h_m+\frac{1-\alpha}{r}\left(Rb+y-b'-r\bar h_m\right).
$$

Insert the newborn row's saving. You get about 6.56 rooms. [`hR_max` binds](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L766), so the code sets rooms to six and spends the balance on consumption. The same requirement makes a two-room owner unit infeasible after a birth. Find the test `ht_c <= 0.0` in [the owner calculation](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L854).

**Stop here on the first pass.** Explain why `hR_pol[s]` can be 4.620 even though 42.621% buy. The array answers “how many rooms if renting?” The probability row answers “which tenure and size?” To calculate realized average rooms for this state, multiply rented rooms by the rental probability and add each owner size times its probability. Try it for both rows before moving on.

## 2. Rebuild the decision

The answer to the rooms exercise is **4.411 rooms without a birth and 5.995 with a birth**. Average space increases by about 1.584 rooms while buying becomes less likely. Now we need to explain how the model produced those choices.

<details>
<summary>Check the arithmetic for expected rooms</summary>

Consider 100 households facing the same choices without a birth. About 57.4 would rent. At 4.62 rooms each, those renters would occupy about 265 rooms. Now add the purchases. Each row below gives one contribution to the average over **all** households, including those that take a different option.

| Choice | Probability | Rooms | Contribution |
|---|---:|---:|---:|
| Rent | 0.573790 | 4.62029 | 2.65108 |
| Buy two | 0.060161 | 2 | 0.12032 |
| Buy four | 0.278360 | 4 | 1.11344 |
| Buy six | 0.087628 | 6 | 0.52577 |
| Buy eight | 0.000062 | 8 | 0.00049 |
| Buy ten | ≈ 0 | 10 | ≈ 0 |
| **Total** | **1** | | **4.41110** |

Numbers are rounded after computing each contribution.

With a birth, almost everyone rents six rooms or buys six rooms. Start at six, subtract two rooms for each four-room buyer, and add two for each eight-room buyer. The subtraction is about $0.00457$ and the addition about $0.000067$, giving $5.9955$. A six-room renter counts just as much as a six-room owner in physical housing demand.

</details>

### Two orders to keep straight

In the household's time, the family decides whether to try, learns the birth outcome, chooses housing and allocates its budget. It then faces survival, earnings risk and changes in the number of children at home. To decide whether to try, it needs to know how well it could live under **each** family outcome. The solver therefore computes housing and consumption values first. This is backward induction within a period as well as across ages.

Open [`solve_bellman_full_markov_income`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L692). Search for the assignments in the left column in order. Read just the right-hand side and ask what uncertainty remains after each step.

The destination $d$ tells you which housing position the household chooses today and inherits tomorrow. An owner carries the size of the home forward. A renter carries only renter status and chooses rooms afresh. Financial wealth just after the housing transaction is $a$. Saving $b'$ is what the household carries forward after spending.

| Assignment inside the age loop | Economic object | What is still open? |
|---|---|---|
| [`Vnr`, then `Vc`, 841–862](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L841) | $C_j(b',d,n,m,z)$, expected continuation at each possible saving level, for destination $d$ | All current choices |
| [`Vd, cd, hd, bd = _savings_stage(...)`, 879–897](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L879) | The best value and associated $c,h,b'$ for a given housing choice and post-transaction wealth | Which house or rental, and the birth outcome |
| [`VH, tcj, prj_full, VI, lpj`, 942–949](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L942) | Value after integrating over tenure tastes and then location tastes, for each possible family outcome | Whether to try and whether it succeeds |
| [`value, action, realized, _`, 975–991](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L975) | Expected value before the attempt decision, action probabilities and birth probabilities | The household's future realized history |

`VI` is the value available **once family size is known**. `V` includes the option to try this period. Reading `V[...,1,1]` as the value immediately after the first birth would give the household the option to try for another child in that same period. Look at the argument passed to `birth_count_menu`.

**Which of the many branches should you read?** Start with [the age loop](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L837). `range(J - 1, -1, -1)` visits indices 16 down to 0, or ages 82 down to 18. On paper set `j=2` and `zz=4`. Then `next_values[:, :, :, j + 1, znext, :, :]` selects age 30 and one future earnings state, leaving five axes. The loop over `znext` weights and adds these slices. This explains why there is no income dimension in `Vnr` even though income is persistent. The current earnings state already selected a row of probabilities.

For housing, [the dispatch condition](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L521) leads to [`tenure_logit_kernel`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L344). A kernel here is a numerical function that repeats the same calculation over many states. `@njit` asks Numba to compile it. The expression `getattr(P, "use_tenure_kernel", True)` means “read this setting, using `True` if the attribute is missing.” To decide which branch runs, check the settings and the whole condition, including the positive taste scale. The adjacent function that picks only the highest value would give a different population distribution.

### Why saving has value

At age 26 survival to the next date is one in this example. An extra unit of saving changes the value of entering age 30 with more resources. For a renter with one child at home, write that continuation as

$$
C_j(b',d,n,m,z)=
\sum_{z'}\Pi_z(z,z')\sum_{m'}\Pi_m(m,m'\mid n)
\,V_{j+1}(b',d,z',n,m').
$$

There is one location, suppressed above. For our newborn row, the child transition weights at $m'=0,1$ are $2/9$ and $7/9$. The implementation uses an independent, constant chance of leaving home. **Even a newborn can leave by the next model date under this approximation.** The model tracks a count, with no individual child ages in this case. This is a substantive simplification when interpreting timing.

Find [`Pi = Pa[:, :, nn]` and `Vnn @ Pi.T`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1473). The first child axis is today's $m$ and the second is tomorrow's $m'$. Multiplication by the transpose averages a row of future values against the probabilities for the current state. Later, the forward equation will send mass along the very same row.

At ages with death risk, [lines 820–862](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L820) mix survival value and bequest utility before applying child aging. At the last age there is only the bequest continuation. In the teaching case an owner leaves $b'+(1-\psi)qH$, where $q$ is the price per room, $H$ owned rooms and $\psi$ the selling cost. A renter leaves $b'$. The model does not multiply $b'$ by $R$ again here. Compare [the switches](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L18) with [the housing component of the estate](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/parameters.py#L139). A bequest motive does not by itself specify who receives the estate.

### Solve one continuous choice

We need the best $b'$ conditional on the residence. Let $a$ denote wealth **after booking any sale or purchase**, expressed in the same units as beginning wealth. It equals $b$ for a renter who keeps renting. Conditional on $a$, let $u_m$ be current flow utility and $\beta$ the four-year discount factor. The program maximizes

$$
u_m(c,h)+\beta C_j(b',d,n,m,z)
$$

over feasible savings. For a renter, $c$ and $h$ follow from the allocation in part 1 for every trial $b'$. For an owner, the house size is fixed within the branch and consumption is what remains.

**Decode utility before reading the fast loop.** [`precompute_shared`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/shared.py#L246) prepares a table for each family. Follow `nk = cs`, the `eqscale` branch, then [`apply_child_preferences`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/child_preferences.py#L11). In this case $m$ counts children at home. Write $s_h=h-\bar h_m$ for renters and $s_h=\chi(H-\bar h_m)$ for owners. The ownership premium $\chi$ scales the services from a given home while physical demand still counts its rooms.

The equivalence scale $e_m=((2+0.7m)/2)^{0.7}$ adjusts the consumption and housing bundle for family size. The parameter $\sigma$ governs curvature over that bundle. The scale $\psi_{\mathrm{child}}$ and curvature $\gamma$ govern the separate utility from children at home. Together these give

$$
u_m(c,h)=\frac{\left(c^\alpha s_h^{1-\alpha}/e_m\right)^{1-\sigma}}{1-\sigma}
+\psi_{\mathrm{child}}m^{1-\gamma}.
$$

`es` in [the numerical functions](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L470) equals $e_m^{\sigma-1}$. The additive benefit is `pc`. The fixed utility cost of a first birth will enter later. The utility term common to all housing options for the same $m$ cancels in **that** tenure comparison. It matters when comparing family outcomes.

You will see `flat_nc` and `unflat_nc`. [These two functions](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/utils.py#L200) temporarily combine the two family axes into one column. `order="F"` makes the first family index vary fastest. For four possible $n$ values, column number is $n+4m$. Column 5 is $(1,1)$, while column 1 is $(1,0)$. The economics has not changed.

**How does Python find the maximum?** Look at the [saved settings](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/metadata.json) for `exhaustive_saving_control` and [the branch that uses it](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L767). It is on. Skip the long golden-section loop below [`if exhaustive_saving`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L710). Follow [`exhaustive_saving_scalar`, 505–578](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L505).

1. Start from the lower borrowing limit and the largest affordable $b'$. Include every interior wealth grid point and, for a renter, the saving level at which desired rooms just hit the cap.
2. Between successive breakpoints, the interpolated continuation value is linear. Call its slope $D$. The current utility formula also stays on one branch throughout that interval.
3. Compare the breakpoints and any interior point where the marginal cost of saving equals $\beta D$. Keep the best value across all intervals. This search allows the continuation slope to jump across intervals.

For the uncapped childless renter write $S=Rb+y-b'$ and $K=[\alpha^\alpha((1-\alpha)/r)^{1-\alpha}]^{1-\sigma}$. Then the marginal utility of spending is $KS^{-\sigma}$. At an interior optimum,

$$
KS^{-\sigma}=\beta D,\qquad b'=Rb+y-\left(\frac{K}{\beta D}\right)^{1/\sigma}.
$$

Look for `optimal_surplus` at [lines 564–570](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L564). Here the saved continuation has slope about 0.243 on the interval $[0.302,0.442]$, giving $\beta D\simeq0.189$ and $b'\simeq0.340$. That candidate lies inside the interval. The newborn renter hits the room cap and therefore uses the **other** formula, `optimal_c`. At a borrowing limit or kink, equality of the two smooth derivatives is the wrong test. Compare feasible deviations on each side. The interval search addresses the interpolated problem. It cannot establish that 120 grid points approximate the underlying continuous problem well.

<details>
<summary>Reproduce the saving choice using two rows of next period’s value function</summary>

Fix the choice to rent and the outcome to no birth. At age 30 the continuation value still depends on earnings. For grid node 48, the probability of earnings state 4 is $0.446443$ and its value is $-0.454589$. This one term contributes $-0.202948$ to the expectation. What about the other eight terms? Each row below describes one possible earnings state next period. Read across a row to see what extra saving buys in that state. Multiply each value by its probability, then add down the column. The current earnings index is still 4.

| Next index | Probability | Value at node 48 | Value at node 49 |
|---:|---:|---:|---:|
| 0 | 0.00017547 | −3.906295 | −3.616649 |
| 1 | 0.00469455 | −2.792620 | −2.630646 |
| 2 | 0.04780190 | −1.893439 | −1.807076 |
| 3 | 0.22410639 | −1.155189 | −1.104408 |
| 4 | 0.44644338 | −0.454589 | −0.424123 |
| 5 | 0.22410639 | 0.150296 | 0.166484 |
| 6 | 0.04780190 | 0.612823 | 0.620547 |
| 7 | 0.00469455 | 0.956562 | 0.960330 |
| 8 | 0.00017547 | 1.216660 | 1.218529 |

Notice how much more the extra wealth is worth at the lowest earnings state than at the highest. The household must choose saving before it learns the next earnings state. This is why the probability weights matter. With no children to age and survival equal to one, the two expectations are

| Node | Wealth | Expected value at 30 |
|---|---:|---:|
| 48 | 0.302326 | −0.498458 |
| 49 | 0.441860 | −0.464522 |

The slope is the change in value divided by the change in wealth. It is positive even though both values are negative. Multiply by $\beta=0.777251$ to get $0.189034$. Here $K=1.048977$, $\sigma=2$ and resources are $2.695391$. Substitution gives

$$
b'=2.695391-\sqrt{1.048977/0.189034}\simeq0.33973.
$$

Does the interior point actually beat both endpoints? Cover the last column and add the two components yourself.

| Saving | Flow utility | Discounted continuation | Sum |
|---:|---:|---:|---:|
| 0.302326 | −0.438340 | −0.387427 | −0.825767 |
| **0.339731** | **−0.445301** | **−0.380356** | **−0.825657** |
| 0.441860 | −0.465482 | −0.361050 | −0.826532 |

Increasing saving from the lower node costs about 0.00696 in current utility and gains 0.00707 in discounted continuation. Those almost cancel. Rounding every saving choice to a grid point could therefore change the amount saved materially while barely moving the value. The code must also compare other intervals to establish a global optimum for the interpolated problem.

</details>

### How can this household buy with zero wealth?

Stay with the same renter and price. Let $\phi$ denote the financed share. [Lines 171–190](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L171) build a nominal down payment $(1-\phi)qH$ and a borrowing limit $-\phi qH$. For a four-room home, $qH\simeq3.020$ and $\phi=0.8$. The nominal down payment is 0.604. It would be reasonable to predict that the household cannot buy.

Now trace `dp_arr` into [`dp_choice`, 899–906](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L899). The saved switch `native_purchase_income` is true. For this renter, the comparison `bg_b < dpn` in [the tenure kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L393) excludes the purchase when

$$
b < \frac{(1-\phi)qH-y}{R}
\quad\Longleftrightarrow\quad
Rb+y < (1-\phi)qH .
$$

Resources of 2.695 clear this test. The code also checks transaction-grid support, the borrowing floor, and whether consumption and housing services are feasible. Current income can finance the purchase in this version. A claim that the buyer must bring 0.604 in liquid wealth before earning anything would be too strong.

**Follow the units through the purchase.** The [tenure kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L387) evaluates the four-room branch at $a=b-qH/R=-2.790$. Substituting into the owner budget gives

$$
c+b'+(\delta+\tau_H)qH=Ra+y=Rb+y-qH,\qquad b'\geq-\phi qH .
$$

The division by $R$ ensures the full purchase price enters once. Here $\delta$ is maintenance and $\tau_H$ the property tax. This particular version charges both on the chosen owner home. Reading the conditional owner policy at `b_grid[46]` would silently give the buyer the house for free.

The transaction falls between `b_grid[25]` and `b_grid[26]`, about $-2.907$ and $-2.767$. The weight on the upper point is about 0.835. The code takes a weighted average of **optimized values at the two nodes**. Averaging consumption first and then applying nonlinear utility generally gives a different answer. You will see this same pair of weights moving people in part 3.

**Try an existing owner.** A seller receives $(1-\psi)qH_{\mathrm{old}}$ in the teaching case. A switch to another home uses $a=b+[(1-\psi)qH_{\mathrm{old}}-qH_{\mathrm{new}}]/R$. Keeping the house triggers no sale or repurchase. Read [the second call to `_savings_stage`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L883) and [the stayer rule](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L908). Before any tighter death or grid limit, a keeper's floor is $\min(b,-\phi qH)$. If $b=-3$ and current collateral covers only 2, the keeper can keep debt of 3, but cannot increase it. A fresh buyer would face the limit of 2. This is why the program stores separate savings for keepers.

### Explain the large drop in buying

Use [the reconstruction](../tools/rebuild_household.py) as a short second reading of the Bellman equation. It takes the saved consumption and saving policies and next age's values as given. It builds current utility, expected continuation, housing choices and the decision to try. The saved current probabilities and the current starting value are used to **check** the answers.

```sh
"$PY" code/model/tools/rebuild_household.py
```

Read [`continuation`](../tools/rebuild_household.py#L100), [`flow_utility`](../tools/rebuild_household.py#L114), [`node_value`](../tools/rebuild_household.py#L131) and [`destination_values`](../tools/rebuild_household.py#L146) in that order. The helper named `continuation` returns $\beta C_j$, so the discount factor is already included. Trace the row for four rooms. These are utility units, so compare alternatives **within** a family outcome. For a purchase the two columns use the same interpolation weights as total value.

| Family outcome | Choice | Current utility | Discounted continuation | Total before tenure taste |
|---|---|---:|---:|---:|
| No birth | Rent | −0.445 | −0.380 | −0.826 |
| | Buy 4 rooms | −0.454 | −0.384 | −0.838 |
| | Buy 6 rooms | −0.488 | −0.371 | −0.859 |
| First birth | Rent | −0.464 | 0.006 | −0.459 |
| | Buy 4 rooms | −0.564 | 0.001 | −0.563 |
| | Buy 6 rooms | −0.523 | 0.031 | −0.492 |

Four rooms used to provide four rooms of space before the ownership premium. With a child, only $4-2.588=1.412$ remain above the requirement. A six-room rental supplies 3.412 above it. The four-room home's current utility disadvantage relative to renting grows from roughly 0.009 to 0.099. Its continuation disadvantage stays around 0.004–0.005. **Almost the entire widening of this particular value gap is in the current flow.** This arithmetic compares optimized bundles. It does not isolate a single primitive such as the room requirement. Isolating that parameter would require changing it and solving again.

Let $W_d$ be each option's total before its tenure taste shock and $\kappa_H$ the dispersion of those shocks. The code uses logit choice probabilities and the associated expected value before observing the shocks, often called an *inclusive value*. With $M=\max_d W_d$,

$$
p_d=\frac{\exp[(W_d-M)/\kappa_H]}{\sum_{\ell}\exp[(W_\ell-M)/\kappa_H]},
\qquad
I=M+\kappa_H\log\sum_{\ell}\exp[(W_\ell-M)/\kappa_H].
$$

In [`tenure_logit_kernel`, 418–435](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L418), `best_tn` is the best option before tastes, `denom` is the sum above, and `VH` is the inclusive value. Subtracting the maximum keeps the largest exponential at one without changing relative odds. The [location step](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L599) contributes zero here because there is one market and its net shift is zero.

**Check the comparison without the rest of the solver.** Divide the probability of buying four rooms by that of renting. The denominator of the logit cancels. Using the saved scale $\kappa_H\simeq0.017504$, the comparison becomes

$$
W_4-W_R=\kappa_H\log(p_4/p_R).
$$

The gap is about $-0.013$ without a birth and $-0.104$ with a birth. The odds fall from about 0.485 to 0.00263. For six rooms the value gap relative to renting barely changes. Its probability rises because the two- and four-room options lose so much weight. This is one reason to compare odds as well as shares.

### Work back to the decision to try

Open [`birth_count_menu`, lines 46–84](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L46). It is short enough to read in full. `k` is the intended number of births. `x` is the realized number. The generic function can handle more, but the inner runner passes `experiment_flags(1)`. Here $k\in\{0,1\}$ until the family reaches three children or exits fertile ages. Four stored slots do not imply four available actions.

Let $I_0$ and $I_1$ be the two housing inclusive values you just computed. Let $F$ denote the first-birth utility cost, $\pi$ the chance of success if trying and $\kappa_F$ the fertility taste scale for a childless household. [`get_fecundity_by_age`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/parameters.py#L21) gives $\pi\simeq0.942$ at 26. The decision is between

$$
U_{\mathrm{wait}}=I_0,\qquad
U_{\mathrm{try}}=(1-\pi)I_0+\pi(I_1-F).
$$

Find `if n == 0 and x > 0`. The cost is paid on success. An unsuccessful attempt leads to the no-birth housing problem. Waiting leaves open the possibility of trying at a later age, already priced into $I_0$.

The housing inclusive values are about $-0.816$ and $-0.456$. The difference of 0.360 falls just short of the cost of 0.375. After weighting by success, trying has a utility disadvantage of about 0.014. The next three calculations use $\kappa_F\simeq0.142565$. They answer three different questions.

| Question | Calculation | Answer |
|---|---|---:|
| Will they try? | $p_A=1/(1+\exp[-(U_{\mathrm{try}}-U_{\mathrm{wait}})/\kappa_F])$ | 47.543% |
| Will a child arrive? | $p_B=\pi p_A$ | 44.765% |
| What is the probability of buying, assessed before the birth draw? | $(1-p_B)p_{\mathrm{buy},0}+p_B p_{\mathrm{buy},1}$ | 29.395% |

The line `realized = action @ kernels` multiplies a row of action probabilities by the matrix of outcome probabilities conditional on each action. Its first column collects both waiting and failed attempts. The return value `kappa * ls` is the value before fertility tastes. It gives $V(s)\simeq-0.724$, which a younger household will use as part of its continuation.

**A useful mistake to make on paper.** Charge $F$ whenever the couple tries. You would subtract an extra $(1-\pi)F$ from the value of trying. At this age that is about 0.022, larger than the actual gap between trying and waiting. A seemingly small timing error can change decisions appreciably.

The reconstruction matches both housing probability rows to within $3\times10^{-8}$ and the initial value to within $10^{-12}$ on this machine. Tenure probabilities are stored as `float32`. This checks one state's Bellman arithmetic at the saved choices. It does not independently optimize every saving choice or certify the calibration.

## 3. Move the population

Read [`forward_distribution_markov_income` near the entrant loop](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L596). In a distribution method a cell contains a mass of households. A choice probability splits this mass deterministically. You do not need to simulate individual draws or assign the most popular option to everyone.

Entrants start in the first age slot as childless renters. Look at [`entry_wealth_grid_weights`, 124–138](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L124). With `native_fixed_reference_entry` on, the function retrieves a wealth distribution **conditional on the income node**. The loop multiplies it by the income weight and entry mass. This allows a relationship between entry wealth and earnings. Replacing the conditional column with an unconditional wealth histogram can change the model even if both marginal histograms match.

### How does a birth probability get into the forward loop?

Go back to [the return tuple](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1093). Item eight, `fert_probs`, becomes `fp`. It is tempting to take that as the probability of a first birth. For childless households, [line 996](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L996) sums probabilities of **trying**. Using it for births would move 47.543% of our cell into parenthood. We need 44.765%. Where is the difference handled?

1. [Lines 983–991](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L983) write the menu's `action` and `realized` results into two separate arrays.
2. [Lines 1085–1088](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1085) attach both arrays to `P`. Python passes the same object to the next function, so the attributes persist beyond the return. In this version `P` carries some results as well as inputs.
3. [The forward loop](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L705) calls [`transition_at_age`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L224). Follow `P.birth_count_realized_probs` into the transition. The success probability has already been applied. Applying it again would undercount births.

Finally inspect [lines 2705–2724](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L2705). A few lines after one calculation of `first_birth_hazard_by_age`, the active branch writes it again using the realized outcomes. When you trace a statistic, find the last assignment that runs.

### Identify the moment within the period

These arrays have the same seven dimensions. They answer different questions. Follow the assignments before relying on a name such as “beginning.”

| Saved field | When measured | Use it for |
|---|---|---|
| [`birth_count_pre_distribution`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L702) | Before the fertility draw, in inherited tenure and wealth | Exposure to a first birth, or weights on the attempt policy |
| [`birth_count_first_birth_tagged_distribution`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L204) | After the draw, retaining just the flow crossing into parenthood | Following new parents rather than all current parents |
| [`birth_count_post_distribution`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1101) | After births, before housing transactions | Weights for choosing tenure conditional on current children |
| [`g_beginning_distribution`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1436) | A copy of the working `g` after fertility in this path | Pre-transaction wealth. It already includes newborns. |
| [`solution.g`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1342) | After current location and tenure transactions, before next-period saving and aging | Current ownership and occupied rooms. See [the actual return](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1502). |

**Follow one source cell.** About 0.467% of the normalized population starts at our address. Multiply its mass by the birth probability to get $0.00466703\times0.447649\simeq0.00208919$ of first births. Find that contribution at the destination $(1,1)$ in the tagged array. The entire post-birth mass there is slightly larger. A household that already had one child and had no further birth can arrive there too.

Look for `post[..., n + x, m + x] += flow` in [`birth_count_transition`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L208). The dots mean “all preceding dimensions.” The `+=` matters because several routes can lead to one destination. The code reads from an unchanged `pre` and writes into a separate `post`. Updating the source in place could give newly arrived households another birth draw in the same period.

### From age 26 to age 30

Follow just the new parents who keep renting. Use [lines 1101–1194](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1101) for survival, tenure and saving, then [lines 1250–1264](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1250) for children and income.

1. Survival is one at this age. The chance of staying a renter after the birth is about 0.869. About 0.001816 of population mass takes this route. The code normalizes the stored tenure probability row before moving mass.
2. For a buyer, the [transaction map](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1321) would first send mass to the wealth grid around $a$. Our renter has no transaction. Because old and new tenure agree, this path goes through `gpt_stay`. The renter saving rule is unchanged by the special owner credit treatment.
3. Saved financial wealth is about 0.317. It lies between grid points 48 and 49, with values 0.302 and 0.442. The fraction sent to the upper point is $(b'-b_{48})/(b_{49}-b_{48})\simeq0.107$. The lower point gets 0.893. Of the renters on this route, $0.001816\times0.893\simeq0.001622$ of population mass goes to node 48.
4. Conditional on today's earnings state 4, the probability of state 4 again is about 0.446. The chance that the child is still home is about 0.778. The joint probability is about $0.446\times0.778\simeq0.347$. Multiply the mass at node 48 by this probability. About $0.001622\times0.347\simeq0.000563$ flows along **this one route** into `(48, 0, 0, 3, 4, 1, 1)`. Other sources contribute too.

This is the same interpolation operation viewed from opposite directions. Backward, a household at $x$ between nodes $L,U$ reads $(1-w)V_L+wV_U$. Forward, mass $\mu$ at $x$ contributes $(1-w)\mu$ and $w\mu$ to the two nodes. Multiply the first expression by $\mu$ and distribute. The result equals the value weighted by the two destination masses. This checks one interpolation step. Check the transaction and saving steps separately. To compare the full backward and forward passes, also verify survival, timing, how out-of-grid points are handled and which probabilities each pass uses.

**Where could mass go missing?** Check [the survival multiplier](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1101) before blaming interpolation. A cohort shrinks with deaths. Fertility by itself changes family composition while conserving household mass. [The final normalization](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1311) rescales the whole stationary cross-section and the recorded birth flows together. It does not make each age group sum to one.

### Calculate a moment yourself

To get the first-birth probability for **all** childless households at age 26, sum first births over wealth, inherited tenure, income and the single market. Divide by the mass at risk at that age. Here is the core of [the exercise](../tools/read_household.py#L78), with the dimensions left visible. Read the subscripts first. To reproduce the calculation, start a fresh `"$PY"` session from the project root.

```python
import sys
sys.path.insert(0, "code/model/tools")
from read_household import load_case, read_array
meta, archive = load_case()
pre = read_array(meta, archive, "solution", "birth_count_pre_distribution")
risk = pre[:, :, :, 2, :, 0, 0].copy()
del pre
outcomes = read_array(meta, archive, "solution", "birth_count_realized_probs")
births = (risk * outcomes[:, :, :, 2, :, 0, 0, 1]).sum()
print(risk.shape, births, risk.sum(), births / risk.sum())
del outcomes
```

Each colon keeps an axis. `risk.shape` is `(120, 6, 1, 9)`. The numerator is about 0.009171 and the denominator is 0.032699. The age-specific probability is **28.047%**, well below the single cell's 44.765%. It covers a four-year interval. Taking a simple mean over grid cells would weight empty states as heavily as common states. Dividing by everyone aged 26 would include existing parents in the denominator.

For housing demand, start instead from `solution.g`. In [`pack_solution_markov_income`, 3212–3222](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L3212), multiply renter mass by `hR_pol` and each owner mass by its physical size. Sum both, respecting the housing-unit normalizer. Do not multiply by tenure probabilities a second time. The current distribution has already made those choices.

## 4. Find the equilibrium

If you can describe the household problem, you can now read the outer loops. Each loop varies a different object. Identify the variable the caller changes and the number it wants back.

| Caller | What changes? | What comes back? |
|---|---|---|
| [`exhaustive_saving_scalar`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L505) | Saving at given resources, family and housing | The best saving choice and utility |
| [`solve_fixed_price`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_price.py#L20) | One proposed house price supplied by its caller | A whole lifecycle of decisions, their distribution and aggregates |
| [`run_phase_b`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L275) | Price, holding preferences and other primitives fixed | A stationary allocation that passes the specified checks, or failure |
| [`make_evaluator`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L103) for a calibration search | A proposed parameter vector supplied by the search | Model moments and a vector of discrepancies after solving for equilibrium |

The everyday runner stops after a stationary solve and reporting. It does not search for new preference parameters. To see how an input travels, follow `beta_annual` through [the data file](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/parameters/best_params.py), [`load_inputs`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/inputs.py#L119) and [`bind_parameters`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/inputs.py#L62). A four-year model needs $\beta=\beta_{\mathrm{annual}}^4$. Follow `h_P` through the same function. It becomes `hbar_first_child_jump`. A search for the literal name `h_P` inside the utility kernel would miss the very object you wanted.

### Which equation pins down the stationary price?

Start at [`workflow.py`, 204–242](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/workflow.py#L204), then [`solve_stationary_ge`, 41–63](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/equilibrium.py#L41). The call goes to [`trial` inside `run_phase_b`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L312). `trial` calls `solve_fixed_price`, then [`observe_price`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L70). The latter takes the solution, reconstructs the pre-birth population, checks its consistency and evaluates the economic accounts. This is why the function named `solve_markov_income_equilibrium` elsewhere in the engine can lead you to a different equation.

In this stationary exercise a generation of births must eventually replace the entering households. Let $E$ be the flow of entering households, $B$ the total number of births counted by the model and $B_3$ the number entering the top family-size bin. That bin represents larger families as well as families with exactly three children. The code assigns it a mean family size $\omega_3$ of about 3.602 for this accounting. Use [`adjusted_births`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/adult_entry.py#L14) and [the outer residual](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L113) to write

$$
B^*=B+(\omega_3-3)B_3,\qquad
f(q)=\frac{B^*(q)}{2.1 E(q)}-1.
$$

The search wants $f(q)=0$. The extra weight applies once on entry into the top bin. It never gives a household the option to have 3.602 children. The conversion 2.1 is an imposed replacement condition, so a match to that number provides no independent evidence about the strength of preferences for children.

**Check the price search yourself.** Open [the saved list of trials](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/native/phase_b_ge/price_search.json). In this replay the initial price already satisfies the tolerance. The next trial repeats it. In general [lines 358–415](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L358) seek a sign change, then use a secant proposal kept inside the bracket. [Lines 417–446](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L417) check a fresh repeat of the selected price. Repeating one root checks reproducibility, leaving open whether other roots exist.

**Where did housing clearing go?** Let $D$ be rooms per normalized household, $N$ household mass, and $A(q)=(u q/\bar r)^\eta$ the supply factor. Here $u$ is the user-cost rate, $\bar r$ a fixed rent anchor and $\eta$ the supply elasticity. Physical supply is $H_0 A(q)$. The same clearing equation $ND=H_0 A(q)$ can be used in two ways.

- This case sets `population_one` in [its recorded inputs](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/input_contract.json). Read [`normalize_observation`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L456). Fix $N=1$ and infer $H_0=D/A(q)$. A zero housing residual follows from this construction.
- With `fixed_h0`, hold $H_0$ fixed and calculate $N=H_0 A(q)/D$. That algebra requires that changing the population scale leave the per-household problem unchanged at the given price. A policy whose transfers depend on total population may break that argument.

Check the actual input even if a README describes a different default. The [saved closure fields](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/metadata.json) include both the operative normalization and alternative implied scales. `P.q` in [`inputs.py`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/inputs.py#L152) is the net return $R-1$. The price called $q$ in this guide is `price` or `p_eq` in the solution. `r_bar` is neither of those.

### Read a calibration moment from both ends

A measurement routine converts the model population into a statistic comparable to a particular sample. Start with the name of one row in [the complete fit table](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/target_fit_new_contract.csv). The corresponding [parameter table](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/parameters_estate_a.csv) records inputs, bounds and proximity flags. Both tables belong to the October teaching case. The December exercise uses its own inputs.

Take `first_birth_rooms`. You might be tempted to use the difference of 1.584 rooms from part 2. That difference compares **one state today**. The [measurement function](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/tools/run_e5f_transition_calibration.py#L1040) describes a four-year comparison, corresponding to the change from event year $-1$ to $+3$. Follow [the adaptation for this birth menu](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/observer_adapters.py#L125), installed by [`build_context`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/reporting.py#L127).

1. Weight the initial childless states by realized first births. Give the birth and no-birth branches the same starting weights.
2. Advance each branch one model period under its own choices. In this comparison there is no added second birth inside the window.
3. [Realize housing at the destination age](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/tools/run_e5f_transition_calibration.py#L1141) and compare rooms. This includes the effect of different saving and tenure decisions along the way.

A later empirical event-study specification may instead average regression coefficients over event bins. Before using a saved row, check the weights, window and comparison group in the measurement function attached to **that run**.

For a scored moment $\ell$, take model minus data, multiply by the square root of its weight, then square and sum over scored rows. [`rescore_rows`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L60) implements this rule and replaces the wealth target for this contract. A validation row is reported for comparison. A normalization is used to construct the equilibrium. Neither enters this sum.

$$
r_\ell(\theta)=\sqrt{w_\ell}\,[m_\ell(\theta)-\widehat m_\ell],
\qquad L(\theta)=r(\theta)^\top r(\theta).
$$

The following check reads the stored rows. It verifies the number of rows and the arithmetic of every scored contribution. It would miss a mislabeled pair of roles if the counts and arithmetic still agreed. To run it, open `"$PY"` in the project root.

```python
import csv, math, sys
sys.path.insert(0, "code/model/tools")
from read_household import CASE
with (CASE / "target_fit_new_contract.csv").open() as stream:
    rows = list(csv.DictReader(stream))

scored = [row for row in rows if row["role"] == "scored"]
assert (len(rows), len(scored)) == (14, 10)
for row in scored:
    gap = float(row["model"]) - float(row["target"])
    assert math.isclose(gap, float(row["gap"]), abs_tol=1e-12)
    loss = float(row["weight"]) * gap**2
    assert math.isclose(loss, float(row["loss_contribution"]), abs_tol=1e-10)

print("Checked", len(scored), "scored moments")
```

For this case the program prints `Checked 10 scored moments`. You can do the same calculation on paper by choosing a scored row of the fit table, covering the gap and loss columns, and reconstructing them from the other three numbers.

**What makes this an identification problem?** A larger first-birth cost and a larger required home can both lower first births. The first cost enters once conditional on success. The room requirement enters housing demand whenever a child is at home. Rooms, ownership and birth timing can help distinguish them. That is a hypothesis about variation. Ten scored rows for ten parameters do not prove that the moments move in ten independent directions.

For a concrete search implementation, open the separate [December calibration driver](../../../output/model/calibration/2026-12-02_earnings_profile/spec_ea_20261202/lm_ea.py#L190). Read it only. At [lines 91–110](../../../output/model/calibration/2026-12-02_earnings_profile/spec_ea_20261202/lm_ea.py#L91) it constructs its own residual vector, including any exclusions or additions. Lines 190–224 change one free parameter at a time, solve again, and stack differences into columns of $J=\partial r/\partial\theta$. The update solves

$$
(J^\top J+\lambda D)\Delta=-J^\top r ,
$$

where $D$ scales the damping term using the diagonal of $J^\top J$ with a small floor. The damping tempers unstable steps. It supplies no new identifying variation. Compare the columns for `first_birth_fixed_cost` and `h_P` after scaling for meaningful parameter changes. If they are nearly proportional, check whether a combination can move far with little loss increase. First check which perturbation solves succeeded. This driver can insert a zero column after a failed solve. Treat that column as missing evidence. The economic sensitivity could be large.

<details>
<summary>Why could two well-measured moments fail to identify two parameters?</summary>

Suppose, purely for illustration, that after rescaling the parameters, a small increase in the first-birth cost changes the two residuals by $(-2,1)$ and a comparable increase in the room requirement changes them by $(-4,2)$. The second column is twice the first. Raise the first parameter by two steps and lower the second by one. To first order, neither residual moves.

A damped numerical step can still exist in this example. Damping cannot tell you which point along that direction the data favor. An additional moment helps if it changes along that direction. For instance, ask whether the two perturbations imply different rental demand among households already raising a child. You would need to calculate those responses to establish that they distinguish the parameters.

</details>

## 5. Read a transition

Now switch to [the December 11 local history launcher](/Users/tommasodesanto/fertility_runs/noxi150_cells_20261211/run_hist.sh). **Open it as text.** Running it starts a job. This is a worked example of tracing a more recent research implementation outside this checkout. It is separate from the October case. The links in this section are local to this Mac. They document the source inspected on December 11, 2026, without certifying any path or selecting a paper version.

The stationary exercise asked which price replaces entrants in a population of fixed composition by age in steady state. In a transition, different generations made plans under different conditions. At a date in the middle of the path, households can be living with the consequences of a decision made four periods ago. They also care about **future** prices. Solving independent stationary economies for successive dates would erase both effects.

### Find what this job actually runs

In [`run_hist.sh`, lines 3–20](/Users/tommasodesanto/fertility_runs/noxi150_cells_20261211/run_hist.sh#L3), trace `P`, `FARM`, `PYTHONPATH` and the final Python command. Here the shell variable `P` is a directory. Inside the model, Python's `P` is an object containing parameters. The job launches [`driver_ea.py`](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L59), with `POLICY=none`, a changing preference for children, and stationary starting conditions. “No policy” still permits the economy to change.

| Read in this order | What to establish |
|---|---|
| [Driver, 59–66](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L59), [runtime builder](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/rough_two_shock_runtime.py#L174), [engine checks](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/transition_runtime.py#L404) | Locate the actual household and distribution functions. The dated path checks a one-birth menu and distinct callbacks for advancing one cohort and forming a stationary population. |
| [Driver, 81–113](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L81), [override file](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/../inputs/override_noxi150.json), [age inputs](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/../inputs/config_noxi150.json), [adapter](../experiments/age_profile_validation/adapter.py#L18) | Read what replaces the reference inputs. The age profile and fecundity settings come through the adapter. Changing the earnings profile triggers a pension calculation at fixed payroll tax. |
| [Driver, 118–132](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L118) | The path of the benefit of children is $\psi_t=\psi_\infty+(\psi_{2007}-\psi_\infty)\rho^t$. Date index zero is 2007. Separate this input from the initial **guesses** for prices and fiscal variables. |
| [Initial and terminal solves](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L422) | Find `ev_init`, `ev_end` and `fc.balance`. The initial stationary population supplies inherited states. The terminal solution supplies values beyond the last date. Each endpoint has its own fiscal calculations. |
| [`run_map`](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L562) and [`mapping`](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/two_shock_runtime.py#L89) | See how a whole trial path and the starting distribution reach the dated solver. Here `q` is the vector of house prices, `b` the vector of **pensions**, and `T` the rebate vector. Household financial wealth is a different object. |

Try two side-by-side comparisons before reading the path solver.

- **What carries over?** Compare [the December attempt menu](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/model/engine/household.py#L1010) with [October's](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L975). The housing values still enter the attempt calculation. Trace [the income-adjusted purchase test](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/model/engine/household.py#L934) again.
- **What changes?** December selects `keeper_buyer` maintenance and `discounted` rent. In [the cost arrays](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/model/engine/household.py#L195), buyers pay property tax but no acquisition-date maintenance. Keepers pay both. [Sale proceeds](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/model/engine/parameters.py#L143) become $(1-\delta-\psi)q_tH$. Applying part 2's buyer budget verbatim would overcharge the new buyer in this version.

### Follow a single price change through time

Imagine raising the anticipated 2015 price while holding the 2011 price fixed. Before considering a single household's saving response, [the rent calculation](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L381) already changes 2011 rent. Under the discounted resale rule,

$$
r_t=(1+\tau_H)q_t-\frac{1-\delta}{R}q_{t+1}.
$$

A landlord expects more resale revenue, so the required current rental payment falls. For a hypothetical $0.10$ increase in the next price, holding the current price fixed, rent falls by $0.10(1-\delta)/R$ per room today. That is one direct channel. The future value of owning and the incentive to save can change as well. You cannot sign the total effect on births from that rent derivative.

Open [`evaluate_path_at_prices`](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L665). Follow the two loops.

**Backward in calendar time.** [`backward_value_path`, 596–614](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L596) starts with `terminal_V`. For each date it loads dated preferences, transfers and pensions, then passes `values[period + 1]` into the household problem. In [the household continuation](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/model/engine/household.py#L877), find `next_values` and `j + 1`. A 26-year-old in 2011 needs the value of being **30 in 2015**. That advances the calendar date and age index together. In stationarity only the age index needs to change.

**Forward in calendar time.** [Lines 678–716](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L678) start with the inherited population, recompute policies with the stored next-date value and check the value against the backward pass. [`evaluate_period`](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_dynamic_population_transition.py#L566) applies fertility and housing decisions and measures demand. [The cohort loop](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_open_population_transition.py#L899) advances survivors. The new young households come from a separate calculation.

**There are two demographic clocks.** A child leaving the parental home changes $m$ in that household. Entry of a new adult household follows earlier birth cohorts. Read [the two calls to `advance_adult_entry_clock`](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L719) and [`SplitBirthEntryQueue.step`](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/../intergen_eqscale_seq_optimized/adult_entry.py#L67). The program tracks raw and top-bin-adjusted counts separately. With split timing, half the potential entrant flow from births now arrives four dates later and half five dates later. For example, 210 adjusted child units correspond to 100 potential entrant households, 50 after 16 years and 50 after 20. No immediate entrant appears just because a modeled child left home.

**Find the outer loop.** [The driver, 664–687](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L664) passes the trial calculation to [`solve_rebate_path`](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/rebate_root.py#L37). For $H$ dates there are $3H$ unknowns. The three groups of discrepancies are housing demand less supply, payroll revenue less pension outlays, and property-tax revenue less rebates. [Lines 99–138](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/rebate_root.py#L99) show how the solver scales them, then checks each group in its own units.

The [numerical update, 131–176](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/e5f_ssj_scaled_step_root.py#L131) solves $J\Delta x=-f$ for a change in log paths. Here $J$ approximates derivatives of **equilibrium residuals with respect to paths**, a different matrix from part 4's calibration Jacobian. Damping and a common step limit control the move. The rank-one update on line 164 uses the change actually taken after projection. A final replay checks the candidate. A change at one date can move demand at others, so there is no reason for this matrix to stay diagonal.

<details>
<summary>Read the matrix update on line 164 one operation at a time</summary>

Call the actual change in log inputs $s$ and the observed change in the scaled residual vector $y$. With the old matrix, the predicted change was $Js$. The difference $y-Js$ measures the prediction error. The command `np.outer` multiplies each entry of that error by each entry of the step. This is Broyden's update,

$$
J_{\mathrm{new}}=J+\frac{(y-Js)s^\top}{s^\top s}.
$$

Multiply both sides by $s$. The extra term becomes $y-Js$, so the new matrix exactly reproduces the change just observed. It tells us much less about directions the solver has never tried.

Imagine an illustrative step changing only the log price in 2015 by $0.02$. Suppose the scaled housing residual in 2011 rises by $0.004$. The updated entry in the 2011 housing row and 2015 price column must be $0.004/0.02=0.2$. This is an off-diagonal response. It can arise because households in 2011 anticipate 2015 prices.

Now suppose the program requested a step of $0.04$ and a bound reduced it to $0.02$. Dividing by the request would give $0.1$, half the observed response per unit change. Find `actual_step` on line 149. Also trace the `continue` on line 162. A rejected trial skips this update.

</details>

**What would make you distrust an apparently successful run?** Read the surrounding driver as well as the solver. This historical launcher enables a [fallback for inherited infeasibility](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L306). The driver can remove up to $10^{-3}$ of mass and rescale the rest. It can [log a failed dated accounting check](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L142) and [accept a best terminal point within a looser tolerance](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L501). Enabling a fallback and using it are different claims. Look in the specific run log for `inherited_mass_removed`, `dated_gate_failed_logged` and `endpoint_accepted_best` before describing its numerical status. A small price residual does not settle whether the inherited distribution was preserved.

## 6. Take the controls

### Do these before looking at the answers

Here are three occupied cells in the **same saved solution**. Each is a childless renter with earnings index 4. For the first two questions, form each household's birth probability from the first two probability columns. Then divide the number of first births in its age group by the childless mass in that age group.

| Age and wealth | Try | Success if trying | Chance of buying¹ | First births at this age | Childless mass at this age |
|---|---:|---:|---:|---:|---:|
| 26, zero | 0.475426 | 0.941576 | 0.293949 | 0.00917117 | 0.0326990 |
| 30, zero | 0.510468 | 0.900144 | 0.287975 | 0.00597075 | 0.0235279 |
| 26, 0.162791 | 0.507994 | 0.941576 | 0.337084 | 0.00917117 | 0.0326990 |

¹ This is the probability assessed in advance. Households actually choose housing after the birth outcome.

<details>
<summary>Reproduce the second and third rows in the terminal from part 1</summary>

```sh
"$PY" code/model/tools/read_household.py --age-index 3
"$PY" code/model/tools/read_household.py --wealth-index 47
```

</details>

1. At age 30, fecundity is lower. Does this particular household have a lower chance of a first birth? Does the answer agree with the change in the age-wide first-birth rate?
2. At age 26, increase only the wealth index from 46 to 47. Which lines in the output must be identical? Which could change? Is this the effect of a wealth transfer in equilibrium?
3. Someone proposes making credit more generous by raising $\phi$. Without solving, locate two direct effects on a renter considering purchase. Explain why their combined effect still does not establish the sign of aggregate fertility.
4. A graph shows a rise in ownership after births, yet our worked example shows a decline. What would you inspect before calling this a bug?

<details>
<summary>Check your answers and diagnose the comparisons</summary>

**1.** At 30 the probability of trying rises to 51.047%. The success probability falls to 90.014%. Their product rises to 45.949%, while the age-wide probability falls to 25.377%. The fixed-state comparison holds wealth, inherited tenure and the earnings index fixed. The weights and behavior of the full childless population also change with age. These two snapshots do not follow the same person over time.

**2.** Wealth rises from zero to about 0.163. The probability of buying, evaluated before the birth outcome is known, rises from 29.395% to 33.708%. Age-specific fecundity and the age-wide numerator, denominator and rate are unchanged. The exercise selects an existing cell. A transfer would require deciding who receives it, how it is financed, whether people anticipate it and which prices can adjust.

**3.** In [`_build_housing_stage_ctx`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L186), the nominal down payment falls and the lower bound on $b'$ becomes more negative. Trace the first into `dp_choice` and the second into [`bf_v`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L423). They relax different tests. The relevant object for trying is the difference in inclusive values with and without a child. Both can rise. The distribution and equilibrium price can also change.

**4.** First match the clock. Our example is a same-period decision at a single starting state. Then match the sample, the weighting and the outcome. Is the graph a transition into ownership among renters, the share of all households owning, or rooms occupied? Trace the figure back to its source array. Compare probabilities at common states using fixed weights, then allow the weights to change. Check for differences in the engine, prices and target definition before interpreting a remaining discrepancy.

</details>

### Stop Python in the middle of a purchase

Use the Python debugger to pause the short reconstruction at [the interpolation line](../tools/rebuild_household.py#L178). You can inspect a local variable while it exists, without adding print statements to the model. If you are reading without Python, use these two stops at the very same line.

| Variables just before line 178 | First stop | Second stop |
|---|---:|---:|
| `(n, m, tenure)` | `(0, 0, 2)` | `(1, 1, 2)` |
| `lo, hi` | 25, 26 | 25, 26 |
| `weight` | 0.835415 | 0.835415 |
| `left[0]` | −0.863419 | −0.604219 |
| `right[0]` | −0.833373 | −0.554436 |

<details>
<summary>Run the debugger on the local Python file</summary>

In the terminal from part 1 run

```sh
"$PY" -m pdb code/model/tools/rebuild_household.py
```

At the `(Pdb)` prompt, enter these commands one at a time. The first sets a breakpoint only for the four-room purchase. The second runs until the program reaches it. The letter `p` means print.

```text
break 178, tenure == 2
continue
p (n, m, tenure)
p (transaction_assets, lo, hi, weight)
p (left[0], right[0])
```

You should see the childless case `(0, 0, 2)`. The program has **yet to execute** the line it shows you. Use the weight $0.8354$ and the node values $-0.86342$ and $-0.83337$ to predict `value`. Should it be closer to the left or the right node?

```text
next
p value
continue
p (n, m, tenure)
p (transaction_assets, lo, hi, weight)
next
p value
quit
```

</details>

The assignment is `value = (1 - weight) * left[0] + weight * right[0]`. Predict both results before reading further.

<details>
<summary>Compare the two purchase values and find the same operation in the solver</summary>

`next` executes the line. You should get $-0.83832$ the first time and $-0.56263$ the second. Why do the weights stay fixed? Buying the same four-room house at the same price leaves identical post-purchase wealth. The child changes the utility and continuation at each node.

Now find `bab`, `Vd[:, tn, id_, nn, cs]` and `v_tn` in [the actual purchase branch](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L393). They correspond to the transaction wealth, the vector of optimized node values and the interpolated result you just inspected. Look for the branch without a grant. In this kernel `b` is a grid **index** and `bg_b` is wealth. Confusing the two would put 46 in the budget instead of zero.

</details>

### A short oral exam

Close the guide. Give a colleague a two-minute explanation starting with the renter who wants more space. Be ready to write three lines on the board.

- Write the attempt utility and point to the line that charges the first-birth cost. Explain why the housing problem is solved first.
- Show how an off-grid savings choice appears in next period's distribution. Explain what would go wrong if you rounded to the nearest point.
- Write the stationary renewal equation. Explain why the transition instead solves a system of dated housing and fiscal equations.

If asked how you know the code does what you think it does, show one check you performed yourself. A persuasive answer states its limit. For instance, rebuilding today's value using tomorrow's stored values checks timing, interpolation and shock integration at that state. It leaves the accuracy of tomorrow's value function open.

### When you come back to a different version

Start from the command or the saved case behind the figure. Find the imported engine, the overrides applied **after** defaults, the state immediately before the outcome and the measurement function. Write them down before reading a long kernel. Here are the main places where the trails diverge.

| Question | Start here |
|---|---|
| Which household calculation did I just study? | [Pinned case](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/metadata.json), [source inventory](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/references/source_identity.json), [input record](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/input_contract.json). The exercises pin the case directory and verify hashes of both metadata and array archive. |
| Which code would the everyday command run? | [Outer runner](../run_model.py), [frontend selection](../tools/frontend_runtime.py), [inner runner](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/run_model.py). The explicit `--preset chain13` route uses [a different workflow](../production/workflow.py). |
| What is the saved 2007 result selected for readout? | From the root use `python3 code/model/tools/read_results.py show base_2007`. Read [the index](../../../output/model/production/readout_index.json) and the selected case's contract. The indexed result and this teaching replay are separate. [The project status](../../../CALIBRATION_STATUS.md) contains earlier selections as well. |
| How does a recent dated run reach the model? | Begin with [the December launcher](/Users/tommasodesanto/fertility_runs/noxi150_cells_20261211/run_hist.sh) and follow part 5. The runtime and saved results live partly outside Git. A clean checkout alone will lack those files and the teaching archive. |
| Why do older explanations show different choices? | The [spring tour](tour.html) covers the older two-location model. The [June guide](../../../docs/model/intergen_interactive_code_guide_20260624.html) covers an earlier one-market implementation. Keep their results and equations with their own versions. |

If the pinned case is absent or a hash check fails, the worked tables are still usable on paper. Do not point the scripts at an arbitrary `latest` directory. A new case needs its own check of the state order, timing, switches and measurement rules.
