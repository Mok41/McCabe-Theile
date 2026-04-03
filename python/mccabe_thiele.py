import numpy as np
import matplotlib.pyplot as plt


# --- VLE ---

def vle(x, alpha):
    return alpha * x / (1.0 + (alpha - 1.0) * x)

def vle_inv(y, alpha):
    return y / (alpha - (alpha - 1.0) * y)


# --- Solver ---

class McCabeTheile:
    def __init__(self, alpha, xD, xB, zF, q, R):
        self.alpha = alpha
        self.xD = xD
        self.xB = xB
        self.zF = zF
        self.q = q
        self.R = R
        self.result = None

    # --- Operating lines ---

    def _rectifying(self, x):
        return (self.R / (self.R + 1)) * x + self.xD / (self.R + 1)

    def _intersection(self):
        if abs(self.q - 1.0) < 1e-9:
            xi = self.zF
            yi = self._rectifying(xi)
        else:
            m_r = self.R / (self.R + 1)
            b_r = self.xD / (self.R + 1)
            m_q = self.q / (self.q - 1)
            b_q = -self.zF / (self.q - 1)
            xi = (b_q - b_r) / (m_r - m_q)
            yi = m_r * xi + b_r
        return xi, yi

    def _stripping(self, x, xi, yi):
        slope = (yi - self.xB) / (xi - self.xB)
        return slope * (x - self.xB) + self.xB

    # --- Minimum reflux ---

    def _calc_R_min(self):
        if abs(self.q - 1.0) < 1e-9:
            x_eq = self.zF
            y_eq = vle(x_eq, self.alpha)
        else:
            lo, hi = self.xB, self.xD
            for _ in range(100):
                mid = (lo + hi) / 2
                y_q = (self.q / (self.q - 1)) * mid - self.zF / (self.q - 1)
                y_v = vle(mid, self.alpha)
                diff = y_q - y_v
                if self.q > 1.0:
                    if diff < 0: lo = mid
                    else: hi = mid
                else:
                    if diff > 0: lo = mid
                    else: hi = mid
            x_eq = (lo + hi) / 2
            y_eq = vle(x_eq, self.alpha)
        return (self.xD - y_eq) / (y_eq - x_eq)

    # --- Solve ---

    def solve(self):
        xi, yi = self._intersection()
        R_min = self._calc_R_min()

        if self.R <= R_min:
            raise ValueError(f"R must be > R_min ({R_min:.4f})")

        x, y = self.xD, self.xD
        stages = [(x, y)]
        feed_stage = -1

        for _ in range(200):
            x = vle_inv(y, self.alpha)
            if x <= self.xB:
                stages.append((self.xB, y))
                break

            if x < xi:
                y = self._stripping(x, xi, yi)
                if feed_stage < 0:
                    feed_stage = len(stages)
            else:
                y = self._rectifying(x)

            stages.append((x, y))

        num_stages = len(stages) - 1
        if feed_stage < 0:
            feed_stage = num_stages

        self.result = {
            "num_stages": num_stages,
            "feed_stage": feed_stage,
            "R_min": R_min,
            "stages": stages,
            "intersection": (xi, yi),
        }
        return self.result

    # --- Plot ---

    def plot(self, save_path=None):
        if self.result is None:
            self.solve()

        r = self.result
        xi, yi = r["intersection"]

        fig, ax = plt.subplots(1, 1, figsize=(8, 8))

        ax.plot([0, 1], [0, 1], "k--", linewidth=0.5)

        xv = np.linspace(0, 1, 200)
        yv = vle(xv, self.alpha)
        ax.plot(xv, yv, "b-", linewidth=1.5, label="VLE")

        xr = np.linspace(xi, self.xD, 50)
        yr = self._rectifying(xr)
        ax.plot(xr, yr, "r-", linewidth=1, label="Rectifying")

        xs = np.linspace(self.xB, xi, 50)
        ys = self._stripping(xs, xi, yi)
        ax.plot(xs, ys, "g-", linewidth=1, label="Stripping")

        if abs(self.q - 1.0) < 1e-9:
            ax.axvline(self.zF, color="purple", linewidth=1,
                       linestyle="-.", label="q-line")
        else:
            xq = np.linspace(self.zF - 0.2, self.zF + 0.2, 50)
            xq = np.clip(xq, 0, 1)
            yq = (self.q / (self.q - 1)) * xq - self.zF / (self.q - 1)
            ax.plot(xq, yq, "purple", linewidth=1, linestyle="-.",
                    label="q-line")

        stages = r["stages"]
        for i in range(len(stages) - 1):
            x0, y0 = stages[i]
            x1, y1 = stages[i + 1]
            x_vle = vle_inv(y0, self.alpha)
            ax.plot([x0, x_vle], [y0, y0], "k-", linewidth=0.7)
            ax.plot([x_vle, x_vle], [y0, y1], "k-", linewidth=0.7)

        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xlabel("x (liquid mole fraction)")
        ax.set_ylabel("y (vapor mole fraction)")
        ax.set_title(f"McCabe-Thiele — {r['num_stages']} stages, "
                     f"feed at stage {r['feed_stage']}")
        ax.legend(loc="lower right")
        ax.set_aspect("equal")
        ax.grid(True, alpha=0.3)

        if save_path:
            fig.savefig(save_path, dpi=150, bbox_inches="tight")
        else:
            plt.show()

        return fig, ax
