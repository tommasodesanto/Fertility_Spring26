# Solving the housing and fertility model

**What house price allows this economy to reproduce itself?** Imagine fixing the price of a room and letting a generation of households make their own decisions. They can rent, buy, save, borrow against a house and try to have children. We want to know whether their children will eventually form enough households to replace the entering generation.

In the stationary model we study first, the price per room $q$ is the unknown. The economy needs 2.1 children per entering household under the model's demographic accounting. Write $E(q)$ for the flow of new households and $B^*(q)$ for births, including the adjustment for large families. We seek a price at which

$$
\frac{B^*(q)}{2.1\,E(q)}-1=0.
$$

The function below measures the discrepancy at a trial price. `actual_births` is $B^*$, `entry` is $E$, and `renewal` is the left side.

[Python: observe_price](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L123-L123)

For example, if 100 households enter and the model predicts 189 children, those children will form 90 households. The code returns $-0.10$. We are 10% short of replacement at this price.

**Where is the price in that line?** It is hidden inside the two quantities we have to compute. Change the price and households reconsider their plans. A couple may delay a birth to save for a down payment. Having a child may also make a rental more attractive than the house they could afford to buy. Both decisions affect what the couple can afford next period.

We will follow one 26-year-old renter through the calculation, then put the household back into the population. In [section 5](#5-finding-the-stationary-price) we will have both numbers needed to evaluate this equation. In [section 7](#7-solving-a-transition) we will see why the equation changes when population and prices can vary over time.

<details>
<summary>Which version is this, and how do I read the code?</summary>

The worked numbers come from the [October 5 stationary case](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/input_contract.json), **Estate A chain 11, provisional**. Its saved inputs, code and household choices are available together. It has one housing market, four-year periods and no choice across cities. The housing supply scale is inferred with total household mass set to one. The [status record](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/PROVISIONAL_STATUS.json) explains the outstanding verification. This example does not select a paper calibration.

Each numbered block below is an excerpt from the named file. Select the filename to see the surrounding source. The file viewer opens at the first line of the excerpt. Select the path to see its full location. **Close** returns to the explanation. The expanded **Contents** lists each problem in solution order.

**Prove which copy runs.** Open [the outer runner, lines 14–42](../run_model.py#L14). On the default path `subprocess.run` launches a second Python process and returns. Consequently, the import of `production.workflow` below the return belongs to the other preset. Follow [`ESTATE_RUNNER`](../tools/frontend_runtime.py#L15) into [the inner runner, lines 6–28](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/run_model.py#L6). Its `sys.path.insert(0, ...)` puts a particular directory first in Python's search. That is how `from model.workflow import run_stationary` selects the model inside the October review bundle. A global search for `household.py` cannot tell you that.

If you follow the calls in a Python editor, [`engine/solver.py`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/solver.py#L5) imports `solve_markov_income_at_prices` from `equilibrium.py`. Open the definition there. The parameter object `P` carries settings such as the discount factor `P.beta`. The object `SD` carries quantities prepared once for repeated use.

The December transition uses a separate implementation. We will identify the changes when we get there. The worked calculations can be read offline. The optional commands in [the exercises](#8-checking-your-understanding) use the saved arrays on Tommaso's Mac.

</details>

## 1. Solving at a given price

### What does one price evaluation do?

Suppose we propose $q=0.7551$. A landlord charges a fraction $u$ of the purchase price as four years' rent. Here $u=0.1803$, so the proposed price implies $r=uq\simeq0.1361$ per room. We can now solve the household problem.

[Python: solve_markov_income_at_prices](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/equilibrium.py#L640-L647)

Read the last three lines from right to left. The function takes the rent `r`, purchase price `p`, parameters `P`, wealth grid `b_grid` and precomputed household quantities `SD`. It returns several arrays. Each answers a question about the choices a household would make **if it reached a particular state**.

- `V` records the expected lifetime utility of starting in that state.
- `bp_pol` records how much wealth to carry forward. `c_pol` and `hR_pol` record consumption and rented rooms conditional on the housing choice.
- `tp` gives the probabilities of the housing alternatives. Even two households starting with exactly the same resources can choose differently because their tastes for housing differ.

To count births we also need to know how many households reach each state. The next call takes the decisions just computed and applies them to entering households as they age.

[Python: solve_markov_income_at_prices](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/equilibrium.py#L650-L653)

Follow one variable across the two blocks. The sixth output of the first call is `tp`. The second call receives it under the name `tenure_probs`. If 100 otherwise identical renters face a 30% chance of buying, the program sends a mass of 30 toward ownership and 70 toward renting. The array `g` records where households end up. `stats` collects quantities such as births.

**Why two passes?** To choose saving at 26, a household must know what wealth will be worth at 30. We solve choices from old to young. To know how many households have savings at 30, we must first know what they did at 26. We count households from young to old. The same economic link forces the two algorithms to run in opposite directions.

### Which household are we solving for?

Take a renter with no children and zero financial wealth. The household is 26. Current earnings depend on age and a persistent earnings shock. The household knows today's shock but must plan for several possible earnings levels at 30.

The program solves the same problem for 120 possible wealth levels, six inherited housing positions, one location, 17 ages, nine earnings states and two family counts. This is the line that reserves space for the answers.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L765-L765)

In economic notation, write the value at the beginning of age $j$ as $V_j(b,d_0,z,n,m)$. Here $d_0$ is inherited tenure and, for an owner, the size of the house. The single location is suppressed in the equation. The actual Python address of our household is `V[46, 0, 0, 2, 4, 0, 0]`.

| Position in `s = (46, 0, 0, 2, 4, 0, 0)` | Meaning at the start of this period | How to decode it |
|---|---|---|
| `46` | Net financial wealth $b$ | `b_grid[46] = 0`. Negative values denote debt. The house is recorded separately. |
| `0` | Inherited tenure and owned size | Renter. Codes 1 through 5 own 2, 4, 6, 8 and 10 rooms. Read `H_own[ten-1]` only for an owner. |
| `0` | Location | One market. This dimension remains in the arrays. There is no sorting across cities in this case. |
| `2` | Age index $j$ | Python starts at zero. The period begins at $18+4j=26$. The next begins at 30. |
| `4` | Earnings state | `z_grid[4]` is about 0.778. Multiply the working-age income profile by this factor. |
| `0, 0` | Children ever born $n$ and currently at home $m$ | A first birth takes $(0,0)$ to $(1,1)$. A subsequent departure can take $(1,1)$ to $(1,0)$. |

Only $0\leq m\leq n\leq3$ is meaningful here. Python allocates a rectangle for convenience. A stored number in a cell with $m>n$ has no economic interpretation. Even an admissible cell can have zero mass.

### What does the household choose first?

At the start of the period, a childless household decides whether to try for a child. If it tries, success is uncertain. **The household learns the birth outcome before choosing its home.** Within each housing alternative it allocates its resources between consumption, housing and saving.

To decide whether to try, the household needs to know how well it could live with and without a child. The computer therefore solves the choices in reverse order. Here is the order inside the age loop.

| What the computer has just solved | What it hands to the next step |
|---|---|
| Value of reaching age 30 with each possible wealth level | `Vc`, the return to saving measured in future utility |
| Best spending and saving for each home and family outcome | `Vd`, the value of each alternative at each level of wealth after the transaction |
| Choice among homes after learning whether a child arrived | `VI`, one value for each family outcome, averaging over housing tastes |
| Choice between waiting and trying | `V`, lifetime value at 26, plus probabilities of trying and of a birth |

The Bellman equation expresses lifetime value today in terms of the best choices today and the value of arriving in each possible state tomorrow. These four rows implement that recursion. The value at 26 will itself become an input to the decision at 22. We will reconstruct the rows in order.

<details>
<summary>How does Python know it should start at the oldest age?</summary>

The age loop starts at index 16, corresponding to 82 years, and stops after index 0, corresponding to 18. The stop argument of `range` is excluded. The test `in_fert` compares the one-based age number with the limits of the fertility window.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L837-L838)

At the last age, the value of leaving an estate closes the recursion. At earlier ages the code can already read `V` at `j + 1` because it just finished that age.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L843-L847)

At ages with death risk, [lines 820–862](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L820) mix survival value and bequest utility before applying child aging. At the last age there is only the bequest continuation. In the teaching case an owner leaves $b'+(1-\psi)qH$, where $q$ is the price per room, $H$ owned rooms and $\psi$ the selling cost. A renter leaves $b'$. The model does not multiply $b'$ by $R$ again here. Compare [the switches](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L18) with [the housing component of the estate](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/parameters.py#L139). A bequest motive does not by itself specify who receives the estate.

</details>

## 2. Choosing rooms and saving

**For now, suppose the household keeps renting and has no child this period. How much should it save?** It earns 2.695 in model units. If it spends all of that, it can live better today. If it saves some, it can afford more consumption or a down payment at 30. It may also want a buffer against low earnings. To compare these uses of a dollar, we need a common unit. We use expected lifetime utility.

Let $c$ denote other consumption, $h$ rented rooms, $b'$ financial wealth carried to age 30, and $R$ the gross return on starting wealth $b$. Write $C_j(b')$ for expected future utility at a given saving choice, holding the family and housing position fixed. The renter's problem at age $j$ is

$$
\max_{c,h,b'}\left\{u_m(c,h)+\beta C_j(b')\right\}
\quad\text{subject to}\quad c+rh+b'=Rb+y.
$$

Here $u_m$ measures current utility and $\beta$ discounts the continuation by one four-year period. The renter also faces a borrowing limit and can rent at most six rooms. The subscript $m$ counts children living at home. We start with $m=0$, then solve the same problem with $m=1$.

The solver has an important shortcut. Once we choose $b'$, we know exactly how to divide the remaining resources between consumption and housing. **Only saving requires a numerical search.** We will build the two terms of the objective and then find their maximizing sum.

### What is a dollar at age 30 worth?

At 26 the household survives to the next period with probability one in this example. But it does not know its next earnings state $z'$. If it saves $b'$ and continues renting, its expected value at 30 is

$$
C_j(b')=\sum_{z'}\Pi_z(z,z')\,V_{j+1}(b',\mathrm{rent},z',0,0).
$$

The row of the transition matrix $\Pi_z$ indexed by current earnings $z$ gives the chances of each future earnings state. The computer already solved age 30. This is how it forms the expectation.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L846-L853)

Set `j=2` and `zz=4`. Since prices are stationary, `continuation_V` is absent and `next_values` points to `V` itself. The loop visits nine possible values of `znext`. Fixing `j + 1` and `znext` removes age and earnings from the calculation. Each colon retains an entire axis. The program averages over **earnings only**. It computes a separate expectation for each wealth level, housing position and family type, all in one array operation.

Take just one entry. If the household carries 0.3023 into next period, earnings state 4 gives it a value of $-0.45459$. That event has probability 0.44644. Its contribution to the expectation is $-0.20295$. The other eight events bring the total to $-0.49846$. The `+=` on line 851 is the summation sign in the equation.

### What changes when a child lives at home?

After a first birth the household can enter age 30 with one child ever born and either zero or one at home. It still has to take the earnings expectation. In addition, it averages over the number of children who remain at home.

Let $A_{m'}$ be the earnings average we just calculated, now for a parent who will have $m'$ children at home. For a parent with one child at home today, the transition probabilities in this example imply

$$
C_j(b')=\tfrac{2}{9}A_0+\tfrac{7}{9}A_1.
$$

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L862-L862)

[Python: apply_child_aging](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1473-L1475)

The first block hands the earnings average `Vnr` to the function that computes this second expectation. Inside that function, `nn` fixes children ever born. `Vnn` puts future values for different counts at home side by side. Each row of `Pi` gives the probabilities of tomorrow's counts for a given count today.

The transpose turns that probability row into a column. The matrix multiplication `Vnn @ Pi.T` therefore computes exactly the weighted sum above. It repeats it for every possible starting count and wealth level.

**What economic assumption did we just uncover?** This version tracks how many children are at home. It does not track their individual ages. Even a newborn has a $2/9$ probability of leaving by the next four-year date under this approximation. That matters when interpreting how long the model predicts housing demand will stay high after a birth.

### Once saving is fixed, how many rooms does a renter choose?

At this point the program has an expected continuation value at each possible saving node. It sends that schedule to the consumption and saving problem.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L879-L882)

Inside `_savings_stage` the first task is to calculate spendable resources. Income $y$ at this age equals the earnings profile times the current shock. The two factors are 3.46647 and 0.77756. There is no transfer in this example.

[Python: income_at_state](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/shared.py#L115-L117)

[Python: _savings_stage](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L295-L298)

In the second block `b` is a vector of wealth levels. The one line `Rv = Rg * b + yj` constructs $Rb+y$ for the entire grid. Our renter sits at index 46, so that entry is $1.0824\times0+2.6954=2.6954$.

Housing gives utility through rooms above a required amount $\bar h_m$. A childless renter has $\bar h_0=0$. A first child raises the requirement to 2.588. At the same rent and income, a parent must now devote part of the budget to those first 2.588 rooms before getting additional housing services.

For a given $b'$, call the resources left after saving and paying for the required rooms $S=Rb+y-b'-r\bar h_m$. With consumption share $\alpha=0.733$, the renter chooses $c$ and extra rooms $h-\bar h_m$ to maximize $c^\alpha(h-\bar h_m)^{1-\alpha}$. The optimal interior allocation spends share $\alpha$ on other consumption and share $1-\alpha$ on extra rooms,

$$
c=\alpha S,\qquad h=\bar h_m+\frac{(1-\alpha)S}{r}.
$$

[Python: full_renter_block_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L761-L768)

Read the first and last three lines together. `Rvb` is spendable resources at one wealth level. `dc` includes the rent on the required rooms. The other minimum expenditure `cbc` is zero here. The division by rent becomes a multiplication by `inv_ri`. Thus `ht_unc` measures **extra** rooms. Line 767 adds back the requirement before comparing with six.

Try the two saving choices the solver will select.

- **Without a birth**, set `bp_best` to 0.340. The renter has about 2.356 left. Spending 26.7% of this on housing buys 4.620 rooms. The remaining 1.727 goes to other consumption.
- **With a first birth**, set `bp_best` to 0.317. After paying for the required rooms, 2.026 remains. The formula gives $2.588+3.973=6.561$ rooms. The cap binds, so line 768 buys exactly six rooms and assigns the rest to consumption.

| Conditional on renting | $c$ | Rented rooms $h$ | $b'$ | Spending plus saving |
|---|---:|---:|---:|---:|
| No birth | 1.727 | 4.620 | 0.340 | 2.695 |
| First birth | 1.561 | 6.000 | 0.317 | 2.695 |

The extra rent comes from both consumption and saving. Multiply the extra 1.380 rooms by the unit rent. You get about 0.188, close to the decline in consumption plus the decline in saving. The script uses unrounded inputs. It also checks each budget.

<details>
<summary>Where do family size and the child benefit enter utility?</summary>

For renters, effective services are $s_h=h-\bar h_m$. For owners, $s_h=\chi(H-\bar h_m)$, where $H$ is the size of the home and $\chi$ the utility premium from ownership. An owner of four rooms still occupies four physical rooms.

The equivalence scale $e_m=((2+0.7m)/2)^{0.7}$ adjusts the consumption and housing bundle for family size. The parameter $\sigma$ governs curvature over that bundle. The scale $\psi_{\mathrm{child}}$ and curvature $\gamma$ govern the separate utility from children at home. Together these give

$$
u_m(c,h)=\frac{\left(c^\alpha s_h^{1-\alpha}/e_m\right)^{1-\sigma}}{1-\sigma}
+\psi_{\mathrm{child}}m^{1-\gamma}.
$$

The following lines set the room requirement when children are present. In the teaching case the first jump is 2.588 and the additional slope per child is zero.

[Python: precompute_shared](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/shared.py#L286-L291)

The next lines compute the separate benefit for positive counts of children at home. The code labels children ever born `n` and those currently at home `m`.

[Python: apply_child_preferences](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/child_preferences.py#L30-L33)

`es` in [the numerical functions](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L470) equals $e_m^{\sigma-1}$. The additive benefit is `pc`. The fixed utility cost of a first birth will enter later. The utility term common to all housing options for the same $m$ cancels in **that** tenure comparison. It matters when comparing family outcomes.

You will see `flat_nc` and `unflat_nc`. [These two functions](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/utils.py#L200) temporarily combine the two family axes into one column. `order="F"` makes the first family index vary fastest. For four possible $n$ values, column number is $n+4m$. Column 5 is $(1,1)$, while column 1 is $(1,0)$. The economics has not changed.

</details>

### How does the solver choose saving between grid points?

The household can save 0.340 even though the surrounding grid points are 0.302 and 0.442. The grid tells the computer where it knows next period's value. We still have to choose saving **between** those points.

Here is the call that selects the search method in this case. A kernel is a numerical routine that repeats a calculation over many states. The [saved settings](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/metadata.json) turn on `exhaustive_saving_control`. The [household solver](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L767) uses this setting to select the branch below.

[Python: full_renter_block_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L710-L713)

`lo` and `hi` are the permissible saving bounds. `Vc_flat[:, c]` is the schedule of continuation values for a single family type. In this block the letter `c` indexes a column of family types. It does not denote consumption.

Within any one grid interval the program approximates tomorrow's expected value by a straight line. The gain in future utility from one more unit saved is the line's slope $D$.

[Python: exhaustive_saving_scalar](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L557-L560)

Here is the calculation for our childless renter.

| Saving node | Wealth | Expected utility at 30 |
|---|---:|---:|
| 48 | 0.302326 | −0.498458 |
| 49 | 0.441860 | −0.464522 |

Divide the increase in expected utility by the increase in wealth. The result is $D=0.24321$. With four-year discount factor $\beta=0.77725$, the gain in today's utility units is $\beta D=0.18903$. If the slope were negative, saving more in this interval would reduce both current and future utility. That explains the `continue` on line 560. The endpoints are still evaluated.

**What does the household give up today?** For a childless renter below the room cap, substitute the spending shares into the utility function. Let $S=Rb+y-b'$ denote expenditure. Using the optimal shares gives $c=\alpha S$ and $h=(1-\alpha)S/r$. Raising the consumption and housing bundle to the power $1-\sigma$ gives the following current utility,

$$
u_0=\frac{K S^{1-\sigma}}{1-\sigma},\qquad
K=\left[\alpha^\alpha
\left(\frac{1-\alpha}{r}\right)^{1-\alpha}\right]^{1-\sigma}.
$$

The first block computes the constant `Kr` and the second evaluates the objective for a trial saving choice. For a childless renter, `ss` is $S$, `es=1` and the separate benefit from children `pc` is zero.

[Python: exhaustive_saving_scalar](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L510-L513)

[Python: _renter_value](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L487-L491)

Line 490 computes current utility. Line 491 adds $\beta C_j(b')$, reading the future value between grid nodes. There is a naming trap here. The argument `r` in `_interp_ranked` is the index used to locate the interpolation interval. The rent has already entered through `Kr`. You can see where the routine [assigns that index](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L544).

Now increase saving by one small unit. Expenditure falls by the same amount, so the marginal cost is $K S^{-\sigma}$. At an interior optimum this equals the discounted gain,

$$
KS^{-\sigma}=\beta D,\qquad b'=Rb+y-\left(\frac{K}{\beta D}\right)^{1/\sigma}.
$$

The program solves this equation analytically on each interval. It switches formula if the renter hits the room cap. A new trial point is relevant only when it falls inside the interval whose slope we used.

[Python: exhaustive_saving_scalar](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L564-L571)

Take the `else` on line 568. In the childless case `es=1`, `dc=0` and `Kr` is $K$. Since `oms` means $1-\sigma$, the coded power `1/(oms-1)` is $-1/\sigma$. That negative exponent flips the ratio inside the parentheses. This is precisely the equation above.

With $K=1.04898$ and $\sigma=2$, the optimal spending level is about 2.356. Subtract it from 2.695 and we recover **saving of 0.340**. The earlier budget is now the solution of a maximization problem.

[Python: exhaustive_saving_scalar](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L575-L578)

Line 575 evaluates the renter's objective at the candidate. The comparison keeps the best value and the saving choice that produced it. The routine also tries the [points where the room cap starts to bind](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L524) and [all interval endpoints](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L542). Taking the best across intervals matters because the value of crossing a future down-payment threshold can change the slope sharply.

<details>
<summary>Check all nine earnings states and compare the interior saving choice with both endpoints</summary>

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

**What leaves this stage?** For each housing alternative we have the best value, consumption, rented rooms and saving. The solver calls these `Vd, cd, hd, bd`. It saves the policies at age `j` and earnings state `zz` before comparing homes.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L895-L897)

For a household that keeps renting, we can now read `hR_pol` and `bp_pol`. To find out whether it actually keeps renting, we still have to value the homes it could buy.

## 3. Buying a home and trying for a child

### Can a renter with zero wealth buy four rooms?

A four-room home costs $4q=3.020$. The lender finances up to $\phi=0.8$ of that price. The down payment is 0.604. Our renter has no financial wealth. Before ruling out the purchase, we need to know **when income becomes available**.

First the solver computes the cash and collateral terms for every size of home. The two constraints are different. The household must be able to cover the down payment when it buys. Its debt after spending must also stay within the mortgage limit.

$$
\text{Down payment}=(1-\phi)qH,\qquad b'\geq-\phi qH .
$$

[Python: _build_housing_stage_ctx](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L188-L190)

For four rooms, `dp_arr` holds 0.604 and `bmo` holds $-2.416$. The minus sign is essential. We store debt as negative financial wealth.

This case allows current income to help pay for the home. The down-payment condition is $Rb+y\geq(1-\phi)qH$. The next block rewrites it as a test on the starting wealth grid,

$$
b\geq\frac{(1-\phi)qH-y}{R}.
$$

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L901-L906)

`income_for_purchase` is a single income for our market, age and earnings state. The extra axes of length one let NumPy subtract it from the down payment for every home and family size. The resulting threshold for four rooms is $(0.604-2.695)/1.082\simeq-1.932$. Zero clears it.

Line 906 similarly expresses a support check in the units of the grid used after purchase. The final choice of $b'$ still has to meet the borrowing limit and leave room for consumption. Passing the first test only lets the household consider the home.

### What does buying cost in lifetime utility?

Compare renting and owning at the **same starting wealth**. A buyer spends $qH$ on the house. In this version the buyer also pays maintenance at rate $\delta$ and property tax at rate $\tau_H$. With size $H$ fixed, the budget becomes

$$
c+b'+(\delta+\tau_H)qH=Rb+y-qH.
$$

We already have a table of optimized choices indexed by wealth. How can we reuse it for a purchase? Find a new wealth coordinate $a$ such that $Ra+y=Rb+y-qH$. Solving gives $a=b-qH/R$. The transaction changes where we read the table.

[Python: tenure_logit_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L387-L394)

The loop is over the five owner alternatives. `to` is the tenure brought into the period. `tn` is the tenure under consideration. Our household has `to=0`. Set `tn=2` to evaluate the four-room home. The purchase price is `hc`, and line 394 sets `bab` to $a=-2.790$.

**Why divide by $R$?** The spending problem will apply $R$ to the grid value. Subtracting $qH$ directly from starting wealth would charge $RqH$ at the spending stage. That would overcharge the buyer by about 0.249 units.

In the absence of a grant or waiver, the kernel uses the following branch.

[Python: tenure_logit_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L404-L407)

`Vd[:, tn, id_, nn, cs]` holds the optimized value of the chosen home at **every** wealth node. The colon leaves wealth free. The remaining subscripts fix the home, market and family. `_interp_with_clip` evaluates that vector at `bab`. The last two lines exclude purchases that fail the initial resources or grid support tests.

The transaction puts the buyer between nodes 25 and 26. If $w$ is the fraction of the distance to the upper node, the purchase value is

$$
W_4=(1-w)V_d(b_{25})+wV_d(b_{26}).
$$

| No birth, buy four rooms | Node 25 | Node 26 |
|---|---:|---:|
| Wealth after the transaction | −2.907 | −2.767 |
| Optimized value | −0.86342 | −0.83337 |
| Weight | 0.1646 | 0.8354 |

The weighted sum is $-0.83832$. Each node already includes its own optimal spending and saving choices. Averaging consumption first and then computing utility would give a different answer because utility is nonlinear.

<details>
<summary>What if the household already owns its home?</summary>

A seller receives $(1-\psi)qH_{\mathrm{old}}$ in the teaching case. A switch to another home uses $a=b+[(1-\psi)qH_{\mathrm{old}}-qH_{\mathrm{new}}]/R$. Keeping the house triggers no sale or repurchase. Read [the second call to `_savings_stage`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L883) and [the stayer rule](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L908). Before any tighter death or grid limit, a keeper's floor is $\min(b,-\phi qH)$. If $b=-3$ and current collateral covers only 2, the keeper can keep debt of 3, but cannot increase it. A fresh buyer would face the limit of 2. This is why the program stores separate savings for keepers.

[Python: full_owner_block_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L908-L911)

Here `bf` is the collateral floor. The first assignment to `total_floor` lets an existing owner retain the old balance. The next line applies a separate restriction for the estate at death. The binding limit is the tighter one. In the [sale calculation](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L409), the program instead credits the seller with sale proceeds before buying a new home.

</details>

### Why would a child make ownership less attractive?

We can now compare optimized values. For each possible home the solver adds current utility to discounted expected utility from age 30 onward. Do this twice, once without a birth and once with a birth. The first-birth cost is still outside this comparison because all homes in the same row of family outcomes would incur the same cost.

| Family outcome | Choice | Current utility | Discounted continuation | Total before tenure taste |
|---|---|---:|---:|---:|
| No birth | Rent | −0.445 | −0.380 | −0.826 |
| | Buy 4 rooms | −0.454 | −0.384 | −0.838 |
| | Buy 6 rooms | −0.488 | −0.371 | −0.859 |
| First birth | Rent | −0.464 | 0.006 | −0.459 |
| | Buy 4 rooms | −0.564 | 0.001 | −0.563 |
| | Buy 6 rooms | −0.523 | 0.031 | −0.492 |

Compare buying four rooms with renting **within the same family outcome**. Without a birth the home loses by 0.013 utility units. With a birth it loses by 0.104. Almost the entire widening is in current utility. The continuation disadvantage is only about 0.004 to 0.005 in both cases.

Why does the flow matter so much? An owner is tied to the purchased size within the period. After a first birth, a four-room home has only $4-2.588=1.412$ rooms above the requirement. A renter can expand to six rooms and enjoy 3.412 rooms above it. Here is where the solver checks usable space for an owner.

[Python: full_owner_block_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L854-L860)

For two rooms, `ht_c` is negative. The program rules out that size at every wealth level for this family. For four rooms the choice is still feasible. The [ownership premium](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L863) scales those remaining services by 1.089, which leaves the four-room home at a substantial space disadvantage.

This decomposition tells us where the value gap appears in the optimized choices. Quantifying how much of it the room requirement causes would require changing that parameter and solving again.

### How do six values become probabilities?

A household observes tastes for the different homes before choosing. We want the probability of buying and the value of having the whole menu **before** those tastes are known. Let $W_d$ be the optimized value before the taste for home $d$, $M$ the largest of those values and $\kappa_H$ the taste scale. The logit probabilities are

$$
p_d=\frac{\exp[(W_d-M)/\kappa_H]}
{\sum_\ell\exp[(W_\ell-M)/\kappa_H]}.
$$

[Python: tenure_logit_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L424-L428)

Read `vals[tn]` as $W_d$ and `best_v` as $M$. Subtracting the best value leaves the largest exponential equal to one. It keeps the arithmetic stable while preserving every ratio of probabilities. `denom` accumulates the sum across alternatives.

We need that sum twice. Dividing the weights by it gives the probabilities. Taking its logarithm gives the expected value of the menu under the model's taste normalization. Economists call this the **inclusive value**,

$$
I=M+\kappa_H\log\left(\sum_\ell \exp[(W_\ell-M)/\kappa_H]\right).
$$

[Python: tenure_logit_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L433-L435)

The probability array has one extra dimension at the end, `tn`. Holding inherited tenure `to=0` fixed and summing the five owner entries gives the chance that our renter buys.

| Outcome this period | Rent | Buy 2 rooms | Buy 4 | Buy 6 | Buy 8 or 10 | Buy any size |
|---|---:|---:|---:|---:|---:|---:|
| No birth | 57.379% | 6.016% | 27.836% | 8.763% | 0.006% | **42.621%** |
| First birth | 86.925% | 0% | 0.228% | 12.843% | 0.003% | **13.075%** |

**The household occupies more space while becoming less likely to own.** Weighting physical rooms by these probabilities gives 4.411 rooms without a birth and 5.995 with one. The main change is the loss of two- and four-room purchases. The chance of buying six rooms actually rises. This compares two outcomes at the same starting state and prices. It is not a causal estimate from household data.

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

<details>
<summary>Verify the value gap directly from the choice probabilities</summary>

**Check the comparison without the rest of the solver.** Divide the probability of buying four rooms by that of renting. The denominator of the logit cancels. Using the saved scale $\kappa_H\simeq0.017504$, the comparison becomes

$$
W_4-W_R=\kappa_H\log(p_4/p_R).
$$

The gap is about $-0.013$ without a birth and $-0.104$ with a birth. The odds fall from about 0.485 to 0.00263. For six rooms the value gap relative to renting barely changes. Its probability rises because the two- and four-room options lose so much weight. This is one reason to compare odds as well as shares.

</details>

<details>
<summary>Which branch runs, and where does the housing value go?</summary>

For housing, [the dispatch condition](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L521) leads to [`tenure_logit_kernel`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L344). A kernel here is a numerical function that repeats the same calculation over many states. `@njit` asks Numba to compile it. The expression `getattr(P, "use_tenure_kernel", True)` means “read this setting, using `True` if the attribute is missing.” To decide which branch runs, check the settings and the whole condition, including the positive taste scale. The adjacent function that picks only the highest value would give a different population distribution.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L942-L947)

The program saves the probabilities separately from the index of the highest-valued alternative. The [location calculation](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L599) takes `VH` to `VI`. There is only one market and its net location shift is zero. In this example the two values coincide.

</details>

### Is it worth trying for a child?

We can finally solve the decision the household makes first. Waiting delivers the value $I_0$ of the no-birth housing menu. Trying succeeds with probability $\pi$ and delivers $I_1$ less a first-birth cost $F$ on success. Failure leads to exactly the same housing menu as waiting.

$$
U_{\mathrm{wait}}=I_0,\qquad
U_{\mathrm{try}}=(1-\pi)I_0+\pi(I_1-F).
$$

Here is how the solver hands the housing values to the fertility decision. Follow `VI` into the function, then see which three arrays receive its outputs.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L983-L991)

For the childless household, `nn=cs=0`. The first output fills the beginning-of-period value at those two indices. The next two store a distribution over actions and a distribution over birth outcomes. The underscore discards a fourth output that this caller does not need.

Inside the function, the program can handle more than one intended birth. The [runner](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/run_model.py#L26) sets the intended-birth limit to one. In this state the loop therefore considers `k=0` and `k=1`. The variable `x` counts **realized** births.

[Python: birth_count_menu](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L61-L68)

Execute the loop on paper. Start with `n=m=0`.

| Intended `k` | Realized `x` | Weight `kernels[k,x]` | Value entering the sum |
|---|---|---:|---|
| Wait | 0 | 1 | `VI[...,0,0]` |
| Try | 0 | $1-\pi$ | `VI[...,0,0]` |
| Try | 1 | $\pi$ | `VI[...,1,1]` minus $F$ |

The increment of **both** family indices on line 66 matters. A newborn increases children ever born and children currently at home. The condition on line 67 charges the first-birth cost only upon success. `VI` already includes the option to try in a future period. Reading today's `V` instead would give the parents another fertility decision in this same period.

At 26 the [age schedule](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/parameters.py#L33) gives $\pi=0.94158$. Waiting is worth $-0.81593$. The housing menu with a child is worth $-0.45618$ before paying $F=0.37465$. A useful way to see the choice is to subtract the two alternatives,

$$
U_{\mathrm{try}}-U_{\mathrm{wait}}
=\pi(I_1-I_0-F)\simeq-0.01402.
$$

Trying has a small utility disadvantage. Some households still prefer trying because they draw different fertility tastes. The program applies the same logit calculation as for housing, now with two alternatives and scale $\kappa_F=0.14256$.

[Python: birth_count_menu](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L71-L75)

[Python: birth_count_menu](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L81-L84)

In the intervening [normalization](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L78), `action_short` becomes a probability vector. Its entries are the chances of **waiting and trying**. Line 83 multiplies that vector by the table of outcome weights. It converts choices into the chances of **no birth and a birth**. The first two probabilities below differ because some attempts fail.

| Question | Calculation | Answer |
|---|---|---:|
| Will they try? | $p_A=1/(1+\exp[-(U_{\mathrm{try}}-U_{\mathrm{wait}})/\kappa_F])$ | 47.543% |
| Will a child arrive? | $p_B=\pi p_A$ | 44.765% |
| What is the probability of buying, assessed before the birth draw? | $(1-p_B)p_{\mathrm{buy},0}+p_B p_{\mathrm{buy},1}$ | 29.395% |

The returned value `kappa * ls` is $V_{j=2}\simeq-0.72396$ at age 26 for our starting state. It goes back into the table needed to solve age 22. The probabilities have a different destination. We will use them next to count births.

<details>
<summary>Check the timing and reproduce this entire comparison</summary>

**A useful mistake to make on paper.** Charge $F$ whenever the couple tries. You would subtract an extra $(1-\pi)F$ from the value of trying. At this age that is about 0.022, larger than the actual gap between trying and waiting. A seemingly small timing error can change decisions appreciably.

Use [the reconstruction](../tools/rebuild_household.py) as a short second reading of the Bellman equation. It takes the saved consumption and saving policies and next age's values as given. It builds current utility, expected continuation, housing choices and the decision to try. The saved current probabilities and the current starting value are used to **check** the answers.

Use the optional terminal setup in [section 8](#8-checking-your-understanding) first.

```sh
"$PY" code/model/tools/rebuild_household.py
```

Read [`continuation`](../tools/rebuild_household.py#L100), [`flow_utility`](../tools/rebuild_household.py#L114), [`node_value`](../tools/rebuild_household.py#L131) and [`destination_values`](../tools/rebuild_household.py#L146) in that order. The helper named `continuation` returns $\beta C_j$, so the discount factor is already included. Trace the row for four rooms. These are utility units, so compare alternatives **within** a family outcome. For a purchase the two columns use the same interpolation weights as total value.

The reconstruction matches both housing probability rows to within $3\times10^{-8}$ and the initial value to within $10^{-12}$ on this machine. Tenure probabilities are stored as `float32`. This checks one state's Bellman arithmetic at the saved choices. It does not independently optimize every saving choice or certify the calibration.

</details>

## 4. Moving the population forward

**Our household has a 44.8% chance of a first birth. What fraction of all childless households aged 26 have a child?** We cannot answer by looking at the fertility rule alone. A high birth probability has little effect on aggregate births if almost nobody reaches that state.

Let $\mu_j(s)$ denote the mass of households entering age $j$ at state $s$. Let $p_B(s)$ be the probability of a birth at that state. Among childless households, the first-birth rate is a weighted average,

$$
\Pr(\mathrm{first\ birth}\mid j,n=0)
=\frac{\sum_{s:n=0}\mu_j(s)\,p_B(s)}
{\sum_{s:n=0}\mu_j(s)}.
$$

The backward pass gave us the probabilities. We now need the weights. We will follow just enough of the population to see where they come from.

### Where do the first weights come from?

The youngest households enter at age 18 as childless renters. To assign each one to a cell, we need a joint distribution of initial wealth and earnings. The program assigns a fraction of entrants to each earnings state. Within that group it uses the distribution of wealth **conditional on those earnings**.

[Python: forward_distribution_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L597-L599)

[Python: forward_distribution_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L605-L609)

The first block selects the wealth nodes and their weights for earnings index `zz`. In the second block `kk` is one of those nodes and `ww` is its conditional share. Multiply that share by the total entry flow and the probability of the earnings state. The result is how much mass to put at that address.

The [wealth routine](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L124) uses a fixed reference distribution for this example. The readiness adjustment `settled_entry_share` is zero here. If half the entrants had a given earnings state and 20% of **that group** had zero wealth, the corresponding cell would receive 10% of entrants. Replacing the conditional share with an overall wealth histogram would erase dependence between wealth and earnings.

### How does a birth move a household?

Start at the beginning of age 26. Our cell contains 0.004667 of the normalized population. A mass of $0.004667\times0.447649\simeq0.002089$ becomes parents. The remainder stays childless. Both groups still have to choose housing.

[Python: forward_distribution_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L702-L708)

The assignment on line 703 saves the population at risk. The computation on line 705 uses a copy of that population. Line 707 replaces the working population with the one **after** births. Line 708 keeps a separate record of just the new parents. This prevents us from accidentally treating everyone with one child as someone who just had a first birth.

Here is the operation inside `transition_at_age` that creates the two groups.

[Python: birth_count_transition](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L208-L216)

For our cell, `x=0` puts the no-birth mass back at $(0,0)$ and `x=1` adds the birth mass to $(1,1)$. The dots preserve all earlier dimensions. The `+=` matters. Other households that already had one child can also arrive at $(1,1)$. Updating the source array in place could give newly arrived households another birth draw.

<details>
<summary>Where does the forward code get the birth probabilities?</summary>

The return tuple of the household solver includes a variable called `fert_probs`. In this branch it summarizes attempts. Using it directly for births would move 47.543% of our cell into parenthood. The correct share is 44.765%.

[Python: solve_bellman_full_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1085-L1087)

The solver attaches two arrays to the same parameter object `P` that it passes to the forward calculation. The next function reads both.

[Python: transition_at_age](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L224-L228)

`birth_count_realized_probs` already includes the probability of success. Applying fecundity a second time would undercount births. See the [assignment of the two arrays](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L989) and the [separate attempt summary](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L995).

</details>

### How do today's savings become tomorrow's wealth distribution?

Follow only the new parents who keep renting. Their conditional rental probability is about 0.869. The mass on this route is therefore $0.002089\times0.869\simeq0.001816$.

[Python: forward_distribution_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1155-L1156)

Here `gs` is mass before the choice and `pr` is the probability of this housing destination. The program [normalizes the stored probabilities](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1140) before multiplying. Survival is one at 26. At older ages the [survival adjustment](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1101) reduces the mass that can reach the next date.

A buyer would first move to the wealth coordinate after purchase. Our renter stays in the same housing position and avoids that transaction. The code keeps same-tenure households separately because owners who keep their home may have a different credit limit.

[Python: forward_distribution_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1187-L1191)

`gf_s` contains the mass. `bpv_s` contains saving for the corresponding households. The renter saves 0.3173. Which of the grid points 0.3023 and 0.4419 should receive the mass?

Both. Let $w$ measure the relative distance of $b'$ from the lower node. The program chooses the split that preserves both total mass and average saving,

$$
w=\frac{b'-b_L}{b_U-b_L},\qquad
\mu_L=(1-w)\mu,\qquad \mu_U=w\mu.
$$

[Python: scatter_cols_kernel](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L205-L209)

Here `k=48`, `k+1=49` and `w` is about 0.107. Of the 0.001816 renters on this route, about 0.001622 go to the lower node and 0.000194 to the upper node. Rounding everyone to node 48 would lose about 0.015 units of saving per household.

**Why use the same weights as in the Bellman equation?** The backward calculation prices a choice between nodes by interpolating future values. The forward calculation places mass on those nodes. The following equality lets you check that the two operations agree for this step.

$$
\mu\big[(1-w)V_L+wV_U\big]=\mu_L V_L+\mu_U V_U.
$$

The full calculation has separate interpolations for [transactions](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/household.py#L1331) and saving. Agreement on this identity checks one step. Survival, clipping, probabilities and timing have to agree as well.

To finish, pass the mass at node 48 through earnings risk and the child's chance of remaining at home.

[Python: forward_distribution_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1259-L1264)

The chance of remaining at earnings state 4 is 0.446. The chance of still having one child at home is 0.778. Multiplying gives about 0.347. The contribution to `g[48, 0, 0, 3, 4, 1, 1]` is $0.001622\times0.347\simeq0.000563$. The age index has advanced to 3. Other histories will contribute to this cell as well.

### What are the first-birth rate and total housing demand?

We can now calculate the weighted average from the beginning of the chapter. The applicable branch reads the distribution **before** births, restricts to $(n,m)=(0,0)$ and sums the probability of every positive birth outcome.

[Python: compute_statistics](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L2716-L2719)

In `source`, wealth, tenure, location and earnings are still free. The inner sum on line 2719 eliminates the birth outcome dimension. The outer sum adds the expected births across all source states. The code then [divides by the mass at risk](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L2722).

$$
\frac{0.00917117}{0.03269903}=0.28047.
$$

Thus **28.0%** of the childless households starting the period at age 26 have a first birth over these four years. The **44.8%** for our renter was just one term in that average. A simple mean across grid cells would give empty states as much influence as common ones.

For housing demand, we need households **after** they have moved and bought or rented. A renter chooses a continuous number of rooms. For an owner the tenure index already identifies the size.

[Python: pack_solution_markov_income](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L3216-L3221)

Line 3217 sums renters' room choices weighted by the mass renting. Line 3219 counts owners of each size and multiplies by the number of rooms in that size. The denominator converts to the housing units used by supply. In the saved case rented rooms contribute about 1.263 and owned rooms 4.427, for **5.690 rooms per household**. Multiplying by tenure probabilities again would count the choice twice.

<details>
<summary>Which distribution should I use for a new statistic?</summary>

These arrays have the same seven dimensions. They answer different questions. Follow the assignments before relying on a name such as “beginning.”

| Saved field | When measured | Use it for |
|---|---|---|
| [`birth_count_pre_distribution`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L702) | Before the fertility draw, in inherited tenure and wealth | Exposure to a first birth, or weights on the attempt policy |
| [`birth_count_first_birth_tagged_distribution`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/birth_count.py#L204) | After the draw, retaining just the flow crossing into parenthood | Following new parents rather than all current parents |
| [`birth_count_post_distribution`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1101) | After births, before housing transactions | Weights for choosing tenure conditional on current children |
| [`g_beginning_distribution`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1436) | A copy of the working `g` after fertility in this path | Pre-transaction wealth. It already includes newborns. |
| [`solution.g`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1342) | After current location and tenure transactions, before next-period saving and aging | Current ownership and occupied rooms. See [the actual return](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1502). |

**Where could mass go missing?** Check [the survival multiplier](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1101) before blaming interpolation. A cohort shrinks with deaths. Fertility by itself changes family composition while conserving household mass. [The final normalization](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/distribution.py#L1311) rescales the whole stationary cross-section and the recorded birth flows together. It does not make each age group sum to one.

</details>

<details>
<summary>Reproduce the numerator and denominator with NumPy</summary>

To get the first-birth probability for **all** childless households at age 26, sum first births over wealth, inherited tenure, income and the single market. Divide by the mass at risk at that age. Here is the core of [the exercise](../tools/read_household.py#L78), with the dimensions left visible. Read the subscripts first. To reproduce the calculation, start a fresh `"$PY"` session after the optional setup in section 8.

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

</details>

## 5. Finding the stationary price

### How many new households will these births support?

We can return to our initial question. At the proposed price we now know the age distribution and how many births occur across all ages. The model has one more accounting problem to solve. Its highest family category represents **three or more children**. Stopping the count at three would understate the size of the next generation.

Write $B$ for raw births and $B_3$ for families crossing into that last category. The accounting assigns families in this category an average of $\omega_3\simeq3.602$ children. Since three births are already counted, add only the excess,

$$
B^*=B+(\omega_3-3)B_3.
$$

[Python: adjusted_births](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/adult_entry.py#L22-L24)

The adjustment applies once, on entering the top category. The household still chooses among integer birth outcomes. In the saved population, raw births are about 0.115212 and entries into the top category are 0.023952. The adjustment adds about 0.014428 children per household, giving 0.129640.

The stationary solver reads births and entry at the proposed price. The following lines call the accounting routine and recover the entering mass from the solution.

[Python: observe_price](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L113-L116)

[Python: observe_price](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L122-L123)

Use the [saved accounts](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/native/phase_b_ge/selected.json) to follow these two divisions. First convert adjusted births into potential entering households. Then compare that flow with the actual entering households.

| Flow per unit of current population | Saved value |
|---|---:|
| Children after the adjustment, $B^*$ | 0.12964026 |
| Households they can eventually replace, $B^*/2.1$ | 0.06173346 |
| Entering households, $E$ | 0.06173346 |

The two household flows agree to the displayed precision. Had we used unadjusted births, we would have concluded that the replacement flow was about 11% too small. That would be a measurement error in the price equation. Changing preferences to fix it would change the economics for the wrong reason.

### What if the proposed price misses?

A price trial solves the household problem, advances the population, then measures the discrepancy $f(q)=B^*(q)/(2.1E(q))-1$. The code calls the solution `live` and the measured accounts `observed`.

[Python: trial](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L329-L332)

A positive discrepancy means that births support more entrants than the stationary economy needs. We have not proved that raising the price must lower births. Housing is both an expense for buyers and a store of wealth for existing owners. So the search looks for two prices where the discrepancy has opposite signs.

[Python: _bracket](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L268-L272)

Now approximate the discrepancy by a straight line between those prices. The price where that line crosses zero is the secant proposal. With endpoints $q_a,q_b$ and residuals $f_a,f_b$ the proposal is

$$
q_{\mathrm{trial}}=\frac{q_a f_b-q_b f_a}{f_b-f_a}.
$$

[Python: run_phase_b](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L401-L410)

For illustration, suppose a price of 0.70 gave a residual of 0.04 and a price of 0.80 gave $-0.06$. Line 403 proposes 0.74. Line 406 keeps proposals between 0.71 and 0.79 so the next trial cannot stay too close to an endpoint. Line 408 solves the economy again at the proposed price. Only the newly computed discrepancy tells us whether the trial worked.

In the [actual saved search](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/native/phase_b_ge/price_search.json), the starting price 0.755107 already passed. The next evaluation repeated that same price. The bracket example above explains what the solver would do after a miss. Repeating one solution leaves open the possibility of other roots.

### Why is there no second search for housing clearing?

A housing market must clear in this model. Which unknown does that equation determine? Let $D$ be rooms demanded per household, $N$ total household mass and $H_0$ the scale of the supply curve. Rent relative to a fixed anchor $\bar r$ determines how much housing is supplied for each unit of scale. With supply elasticity $\eta$, clearing requires

$$
ND=H_0\left(\frac{u q}{\bar r}\right)^\eta .
$$

The [recorded inputs](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/input_contract.json) set `population_one`, so $N=1$. The code solves this equation for **the scale of supply**.

[Python: normalize_observation](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L463-L467)

At the price just checked, rent is about 0.13613. Divide it by 0.16 and raise to the power 0.63. The supply factor is about 0.903. The 5.690 rooms we counted imply $H_0\simeq6.300$ using the unrounded inputs. Line 467 multiplies the inferred scale back by the same factor. A zero housing gap therefore follows from the construction.

That distinction is important for explaining the model. **The replacement condition selects the price. Housing demand at that price pins down the supply scale.** Clearing here is no independent validation of the supply elasticity. A counterfactual that keeps the housing stock or the supply scale fixed must say what other variable adjusts.

<details>
<summary>What changes if the supply scale is fixed?</summary>

With `fixed_h0`, hold $H_0$ fixed and calculate $N=H_0 A(q)/D$. That algebra requires that changing the population scale leave the per-household problem unchanged at the given price. A policy whose transfers depend on total population may break that argument.

Check the actual input even if a README describes a different default. The [saved closure fields](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/metadata.json) include both the operative normalization and alternative implied scales. `P.q` in [`inputs.py`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/inputs.py#L152) is the net return $R-1$. The price called $q$ in this guide is `price` or `p_eq` in the solution. `r_bar` is neither of those.

Start at [`workflow.py`, 204–242](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/workflow.py#L204), then [`solve_stationary_ge`, 41–63](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/equilibrium.py#L41). The call goes to [`trial` inside `run_phase_b`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L312). `trial` calls `solve_fixed_price`, then [`observe_price`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L70). The latter takes the solution, reconstructs the pre-birth population, checks its consistency and evaluates the economic accounts. This is why the function named `solve_markov_income_equilibrium` elsewhere in the engine can lead you to a different equation.

</details>

## 6. Estimating the parameters

### Which problem is the optimizer solving?

Suppose we want to learn how costly a first child is and how much extra space children require. Neither parameter is directly observed. We choose values for them, solve the economy, and compare the implied outcomes with data. Then we change the parameters and solve the economy again.

This gives us three distinct numerical questions. The innermost problem chooses saving. The price search makes the population reproduce itself at the proposed parameters. The calibration search asks which parameters make the equilibrium resemble the data.

| Caller | What changes? | What comes back? |
|---|---|---|
| [`exhaustive_saving_scalar`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/engine/kernels.py#L505) | Saving at given resources, family and housing | The best saving choice and utility |
| [`solve_fixed_price`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_price.py#L20) | One proposed house price supplied by its caller | A whole lifecycle of decisions, their distribution and aggregates |
| [`run_phase_b`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/native_phase_b.py#L275) | Price, holding preferences and other primitives fixed | A stationary allocation that passes the specified checks, or failure |
| [`make_evaluator`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L103) for a calibration search | A proposed parameter vector supplied by the search | Model moments and a vector of discrepancies after solving for equilibrium |

The everyday runner stops after a stationary solve and reporting. It does not search for new preference parameters. To see how an input travels, follow `beta_annual` through [the data file](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/parameters/best_params.py), [`load_inputs`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/inputs.py#L119) and [`bind_parameters`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/inputs.py#L62). A four-year model needs $\beta=\beta_{\mathrm{annual}}^4$. Follow `h_P` through the same function. It becomes `hbar_first_child_jump`. A search for the literal name `h_P` inside the utility kernel would miss the very object you wanted.

### How do we measure the housing response to a first birth?

Our renter's expected housing was 5.995 rooms with a birth and 4.411 without one. Their difference, 1.584 rooms, compares two outcomes **today for one starting household**. The calibration row `first_birth_rooms` instead follows a group of new parents over four years. Why could its value differ?

Imagine two otherwise identical copies of the group that has a first birth. In one copy those households have the child. In the comparison copy they remain childless over the window. Both copies start with the same wealth, income and tenure weights. Each makes its own housing and saving decisions. By the end of the window they can differ in wealth as well as family size.

In this implementation, the [birth-count adapter](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/observer_adapters.py#L125) changes how the [base measurement function](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/tools/run_e5f_transition_calibration.py#L1040) identifies the first-birth group. It uses the flow that crossed into parenthood in section 4. The comparison group gets those same starting weights in the childless cells. After advancing both groups, the following block computes the difference.

[Python: first_birth_housing_response](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/tools/run_e5f_transition_calibration.py#L1165-L1173)

`j + horizon` is the date when we measure housing, one model period after the starting point. This comparison corresponds to the change from event year $-1$ to $+3$. There is no additional fertility decision in that window. `mass` is the weight of the first-birth group being processed. The last line divides the sum of weighted differences by total first-birth mass.

This is why taking a simple average of the two housing policies over the grid would be wrong even if every individual policy were correct. We would miss who actually becomes a parent and how the two groups' financial positions change over time.

<details>
<summary>Why the source of a measurement function matters here</summary>

[`build_context`](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/reporting.py#L128) installs the following change to the measurement function when the program starts. Each pair of strings gives the old and replacement text. The [experiment settings](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L18) select the count-based fertility calculation.

[Python: install_birth_count_observers](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/observer_adapters.py#L126-L135)

The original lines multiply attempted births by fecundity. The replacement constructs a population at risk and takes the new parents marked by the forward transition. This change happens before the final housing comparison above. Reading just the original function in isolation would miss it.

A later empirical event-study specification may instead average regression coefficients over event bins. Before using a saved row, check the weights, window and comparison group in the measurement function attached to **that run**.

</details>

### How does the code turn a measurement into a loss?

A measurement routine converts the model population into a statistic comparable to a particular sample. Start with the name of one row in [the complete fit table](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/target_fit_new_contract.csv). The corresponding [parameter table](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/parameters_estate_a.csv) records inputs, bounds and proximity flags. Both tables belong to the October teaching case. The December exercise uses its own inputs.

Let $m_\ell(\theta)$ denote the equilibrium prediction for moment $\ell$ at parameter vector $\theta$. Its counterpart in the data is $\widehat m_\ell$. Write $w_\ell$ for the weight. We minimize a weighted sum of squared differences.

$$
r_\ell(\theta)=\sqrt{w_\ell}\,[m_\ell(\theta)-\widehat m_\ell],
\qquad L(\theta)=r(\theta)^\top r(\theta).
$$

The program constructs the vector first. It takes the square root of the weight because the next operation squares the residual.

[Python: rescore_rows](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L74-L79)

Only rows marked `scored` enter the objective. A normalization helps construct the equilibrium. A validation row lets us compare a prediction with data outside the objective. Neither adds a residual to this vector. The preceding [wealth adjustment](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L70) replaces one empirical target, so the check on line 75 matters when comparing runs.

[Python: evaluate](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/code/model/experiments/birth_count_choice/model/estate_contract.py#L128-L132)

`residual @ residual` is the dot product of the vector with itself. As an arithmetic example, a gap of 0.10 with weight 25 enters the vector as 0.50 and contributes 0.25 to the loss. Multiplying by 25 before taking the dot product would give 6.25 instead. That error would change which parameters the optimizer prefers.

<details>
<summary>Verify every scored term in the saved table</summary>

The following check reads the stored rows. It verifies the number of rows and the arithmetic of every scored contribution. It would miss a mislabeled pair of roles if the counts and arithmetic still agreed. To run it, use the optional setup in section 8 and start `"$PY"` in the project root.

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

</details>

### Can the data distinguish two different costs of children?

A larger first-birth cost and a larger room requirement may both reduce first births. But the fixed cost is paid once on success. The requirement affects demand every period a child lives at home. That distinction suggests looking at housing responses and birth timing jointly. How can we check whether they carry distinct information?

The separate [December calibration driver](../../../output/model/calibration/2026-12-02_earnings_profile/spec_ea_20261202/lm_ea.py#L91) provides an example. Its own residual definition must be checked before comparing it with October. At a candidate vector, it changes one free parameter at a time, re-solves equilibrium and measures the change in **all** residuals.

[Python: main](../../../output/model/calibration/2026-12-02_earnings_profile/spec_ea_20261202/lm_ea.py#L201-L204)

`xx` is a copy of the current parameter vector. Index `i` selects the single coordinate being moved. Each call to `solve` holds the other coordinates fixed but lets the equilibrium price adjust. In principle the resulting column of the derivative matrix is

$$
J_{\cdot i}\simeq\frac{r(\theta+h_i e_i)-r(\theta)}{h_i}.
$$

[Python: main](../../../output/model/calibration/2026-12-02_earnings_profile/spec_ea_20261202/lm_ea.py#L210-L212)

A successful solve contributes exactly that difference quotient. A failed one can contribute a column of zeros. If a column looks uninformative, the first thing to check is whether the perturbation ever produced a valid equilibrium.

The optimizer uses the local approximation $r(\theta+\Delta)\simeq r(\theta)+J\Delta$. It looks for a step that reduces the squared residuals while penalizing excessively large moves. The corresponding linear system is

$$
(J^\top J+\lambda D)\Delta=-J^\top r ,
$$

[Python: main](../../../output/model/calibration/2026-12-02_earnings_profile/spec_ea_20261202/lm_ea.py#L215-L220)

`A` is $J^\top J$, `g` is $J^\top r$ and `Dg` uses the diagonal of `A` with a small floor. The driver tries different amounts of damping $\lambda$, projects proposals back into bounds and evaluates the actual equilibria. A good prediction from the linear approximation is only a reason to try the point.

**Identification is a separate question.** Compare the columns for the first-birth cost and the room requirement after rescaling for economically meaningful changes. If they point in nearly the same direction, the model may fit well for many combinations. Having ten scored moments and ten free parameters cannot rule that out.

<details>
<summary>Why could two well-measured moments fail to identify two parameters?</summary>

Suppose, purely for illustration, that after rescaling the parameters, a small increase in the first-birth cost changes the two residuals by $(-2,1)$ and a comparable increase in the room requirement changes them by $(-4,2)$. The second column is twice the first. Raise the first parameter by two steps and lower the second by one. To first order, neither residual moves.

A damped numerical step can still exist in this example. Damping cannot tell you which point along that direction the data favor. An additional moment helps if it changes along that direction. For instance, ask whether the two perturbations imply different rental demand among households already raising a child. You would need to calculate those responses to establish that they distinguish the parameters.

</details>

## 7. Solving a transition

### What changes when households expect prices to move?

Imagine that in 2011 households learn that homes will be worth more in 2015. Could this change births in 2011, even if today's purchase price stays fixed?

In a stationary economy, solving age 30 once gives every 26-year-old the continuation value they need. In a changing economy, **being 30 in 2015 can be different from being 30 in 2019**. Households also arrive in 2011 with wealth, children and homes chosen under earlier conditions. Solving a fresh stationary model at each date would discard both anticipation and history.

For this chapter we switch to the [December 11 experiment](/Users/tommasodesanto/fertility_runs/noxi150_cells_20261211/run_hist.sh). The economic input that changes over time is the benefit of children. The numerical unknowns are entire paths of house prices, pensions and property-tax rebates. The experiment starts from a stationary population. The terminal solution supplies values beyond the last date. The code below illustrates the algorithm. No new transition was solved for this guide.

<details>
<summary>Which inputs and accounting rules changed?</summary>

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
- **What changes?** December selects `keeper_buyer` maintenance and `discounted` rent. In [the cost arrays](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/model/engine/household.py#L195), buyers pay property tax but no acquisition-date maintenance. Keepers pay both. [Sale proceeds](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/model/engine/parameters.py#L143) become $(1-\delta-\psi)q_tH$. Applying section 3's buyer budget verbatim would overcharge the new buyer in this version.

</details>

Start with the landlord. Buying a room costs $q_t$ today, plus property tax $\tau_Hq_t$. The landlord expects to recover the depreciated value of the room next period. Under the discounted resale rule used here, rent covers today's cost less the present value of that resale.

$$
r_t=(1+\tau_H)q_t-\frac{1-\delta}{R}q_{t+1}.
$$

[Python: rents_from_asset_prices](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L381-L385)

The first branch is active. `current` and `next_prices` hold prices one date apart. Holding the 2011 price fixed, a rise of 0.10 in the 2015 price lowers 2011 rent by $0.10(1-\delta)/R$ per room. A family planning a birth could now rent more space at lower cost. The investment value of ownership also rises. The net fertility response requires solving the household problem again.

### Why does the backward pass have two time indices?

For a trial path we want an optimal choice at **each age on each date**. The value that matters for a household of age $j$ at date $t$ is the value at $j+1$ and $t+1$. Suppressing the uncertainty for a moment, the term in the objective looks like $\beta V_{t+1,j+1}(s')$.

The outer loop moves through calendar time. It starts with the terminal value, then works from the last date toward the first.

[Python: backward_value_path](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L596-L601)

At each date the program updates fiscal variables and calls the dated household solver. Look for where tomorrow's value enters and today's answer leaves.

[Python: backward_value_path](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L605-L613)

The argument `continuation_V` carries **all ages** for the next calendar date. In section 2 this argument had its default value of `None`. Inside the December household solver we see the second index.

[Python: solve_bellman_full_markov_income](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/model/engine/household.py#L881-L887)

Line 881 selects the 2015 table when solving 2011. With `j=2`, line 886 reads its fourth age slot, age 30. It would be a substantive economic error to read age 30 from 2011, even if the arrays had the correct dimensions and the program ran without an exception.

### Which households are actually present at each date?

We now know the value of being in each state at each date. We still need the population weights. The forward pass starts from the inherited population and the births that will generate entrants in coming years.

[Python: evaluate_path_at_prices](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L678-L682)

At each date the code reconstructs policies using the next date's stored values. This saves having to keep every policy array from the backward pass. It also gives us a useful check. If both passes solved the same household problem, their current values should agree.

[Python: evaluate_path_at_prices](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L702-L709)

The maximum absolute discrepancy on line 705 checks that calculation. The next call supplies `state.g_pre`, the actual distribution before births. The [period evaluation](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_dynamic_population_transition.py#L566) then measures choices and current demand. Agreement on values does not guarantee that the right distribution was supplied.

To form the population next period, advance existing households by one age. A fraction survive and the rest leave the population. The code below selects each age, then passes the survivors to the [cohort transition](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_open_population_transition.py#L904) with the housing and saving policies.

[Python: advance_sequential_calendar_distribution](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_open_population_transition.py#L899-L903)

Who fills the youngest slot? The model distinguishes a child leaving home, which changes $m$ for the parents, from an adult household entering the economy. It schedules entry using **past births**. Under the split timing rule, half of the potential entrants generated today arrive 16 years later and half 20 years later.

[Python: step](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/../intergen_eqscale_seq_optimized/adult_entry.py#L69-L75)

Suppose there are 210 adjusted births today. At 2.1 children per future household, this generates 100 potential entrants. `half` is 50. Line 70 takes the mass already due from earlier cohorts. Lines 72–73 remove the first element of each queue and append 50 to each tail. The newly added 50s cannot enter immediately.

The [two calls that update the queues](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L726) track adjusted and raw births separately. The [entrant assignment](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/run_e5f_perfect_foresight_transition.py#L748) takes the due flow, applies the relevant entry rules, and fills age slot zero. The stationary replacement equation from section 5 need not hold at each date.

### How does the solver change the entire path?

The economy must satisfy three conditions at every date. Housing demand must equal supply. Payroll revenue must cover pensions. Property-tax revenue must fund the rebates in this experiment. When any of these fail, a change to one date can affect behavior at several others.

For $H$ dates, the program proposes $3H$ positive numbers. Its [input convention](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/rebate_root.py#L42) lists prices first, then pensions, then rebates. The next block collects the three groups of discrepancies in the corresponding order.

[Python: evaluate_joint](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/experiments/birth_count_choice/rebate_root.py#L111-L115)

With two dates, for example, the first two rows describe housing at dates one and two. Rows three and four describe pensions. The last two describe rebates. `row_scale` adjusts the relative numerical scales. The economic checks still have to hold for each group.

Let $x$ be the logarithms of the proposed paths and $f(x)$ the scaled discrepancies. A matrix $J$ approximates how each discrepancy changes with each log input. We want $f(x+\Delta x)=0$. Linearizing gives the system $J\Delta x=-f(x)$.

[Python: solve_price_path_scaled](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/e5f_ssj_scaled_step_root.py#L134-L138)

The right side is the negative of the discrepancies we just stacked. This is a different derivative matrix from the calibration chapter. There the columns were changes to preference and other structural parameters. Here one column can describe the effect of changing the 2015 house price on housing demand and public finances across **all dates**.

[Python: solve_price_path_scaled](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/e5f_ssj_scaled_step_root.py#L144-L149)

`active_damping` reduces the proposed move. If any component still moves too far, line 147 scales the whole step proportionately. The exponential returns the variables to levels. Projection enforces bounds. The final line recovers the move that actually took place. That distinction matters when the solver learns from the new evaluation.

[Python: solve_price_path_scaled](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/e5f_ssj_scaled_step_root.py#L163-L165)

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

Once the candidate satisfies the numerical criterion, the solver [evaluates it one more time](/Users/tommasodesanto/fertility_runs/pension_frozen_20261024/farm_newacct/code/model/tools/e5f_ssj_scaled_step_root.py#L166). To judge the solution, check three things. Did the household values reproduce? Did population accounting preserve the intended cohorts? Did all three market and budget conditions clear?

**What would make you distrust an apparently successful run?** Read the surrounding driver as well as the solver. This historical launcher enables a [fallback for inherited infeasibility](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L306). The driver can remove up to $10^{-3}$ of mass and rescale the rest. It can [log a failed dated accounting check](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L142) and [accept a best terminal point within a looser tolerance](/Users/tommasodesanto/fertility_runs/noxi150_pol_20261210/scripts/driver_ea.py#L501). Enabling a fallback and using it are different claims. Look in the specific run log for `inherited_mass_removed`, `dated_gate_failed_logged` and `endpoint_accepted_best` before describing its numerical status. A small price residual does not settle whether the inherited distribution was preserved.

## 8. Checking your understanding

A useful test of whether you know the implementation is whether you can explain what will change **before** reading a new output. The exercises below use the same saved case as sections 1–6. You can answer them with the tables on this page. Use Python if you want to inspect the underlying arrays yourself.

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

<details>
<summary>Read the two housing probability rows directly from the saved arrays</summary>

**Before looking at the two rows, predict the shape of `tp[s]`.** If you want to reproduce them in the terminal from the optional setup above, start Python with `"$PY"` and run the following lines. [`read_array`](../tools/read_household.py#L40) translates a field name into the numbered array in the saved archive using [the metadata](../../../output/model/review_bundle_estate_a/Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases/20261005T182914056402Z_a150bbb2/metadata.json). You only need one large array at a time.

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

</details>

### Do these before looking at the answers

Here are three occupied cells in the **same saved solution**. Each is a childless renter with earnings index 4. For the first two questions, form each household's birth probability from the first two probability columns. Then divide the number of first births in its age group by the childless mass in that age group.

| Age and wealth | Try | Success if trying | Chance of buying¹ | First births at this age | Childless mass at this age |
|---|---:|---:|---:|---:|---:|
| 26, zero | 0.475426 | 0.941576 | 0.293949 | 0.00917117 | 0.0326990 |
| 30, zero | 0.510468 | 0.900144 | 0.287975 | 0.00597075 | 0.0235279 |
| 26, 0.162791 | 0.507994 | 0.941576 | 0.337084 | 0.00917117 | 0.0326990 |

¹ This is the probability assessed in advance. Households actually choose housing after the birth outcome.

<details>
<summary>Reproduce the second and third rows in the terminal from the optional setup above</summary>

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

In the terminal from the optional setup above run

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
| How does a recent dated run reach the model? | Begin with [the December launcher](/Users/tommasodesanto/fertility_runs/noxi150_cells_20261211/run_hist.sh) and follow section 7. The runtime and saved results live partly outside Git. A clean checkout alone will lack those files and the teaching archive. |
| Why do older explanations show different choices? | The [spring tour](tour.html) covers the older two-location model. The [June guide](../../../docs/model/intergen_interactive_code_guide_20260624.html) covers an earlier one-market implementation. Keep their results and equations with their own versions. |

If the pinned case is absent or a hash check fails, the worked tables are still usable on paper. Do not point the scripts at an arbitrary `latest` directory. A new case needs its own check of the state order, timing, switches and measurement rules.
