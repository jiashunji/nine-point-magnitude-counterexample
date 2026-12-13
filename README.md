# Nine Points with Nonmonotone Magnitude

**Jiashun Ji** &nbsp; · &nbsp; [Read the illustrated proof (PDF)](./nine-point.pdf) &nbsp; · &nbsp; [View the verification code](./verify.py)

**Nine points suffice for a counterexample to magnitude monotonicity.** Start with a cube of side length $\sqrt{2}$. Replace one corner by two points, one unit in each direction along a fourth axis. With squared Euclidean distance, these nine points form a metric space $X$ of negative type.

As the scale factor $t$ increases from zero, the magnitude initially decreases.

$$
M_X(t)=\frac{3}{2}-\frac{25}{2}t+O(t^2)
\qquad (t\downarrow 0).
$$

The curve reaches its unique minimum at $t_\ast \approx 0.028816$ and then rises. **Removing any point eliminates the drop.** Every proper subspace with at least two points has strictly increasing magnitude.

Together with [Gomi and Tsuji's four-point theorem](https://arxiv.org/abs/2608.15720v2), this gives $5 \le n_{\min} \le 9$ for the smallest possible counterexample. The proof leaves open whether a different metric on five to eight points could work.

## Verify the result

Run `python verify.py` with Python 3.10 or later. The script uses only the standard library and checks the derivative signs for all 501 proper subsets of sizes 2 through 8 using exact arithmetic.
