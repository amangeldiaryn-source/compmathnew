# Computational Mathematics — Assignment 1

**Topic:** Numerical methods for solving nonlinear equations  
**Set:** D  
**Team:** T4 (Secant and Müller)  
**Student:** [Aryn Amangeldi]  
**Group:** [MCS-2502]

## 1. Introduction

The aim of this assignment is to find the roots of four nonlinear equations using six numerical methods and compare their convergence. The methods were implemented in C++ in Visual Studio. The program displays the results for each problem and saves iteration data to `steps.csv`.

The stopping condition is a step size $|x_{n+1}-x_n|<10^{-9}$ or a zero calculated residual. Each method is limited to 200 iterations. A non-finite approximation or $|x|>10^{12}$ is treated as divergence. The residual is $|f(x)|$; it measures how closely the approximation satisfies the equation.

| Problem | Equation $f(x)=0$ | Interval $[a,b]$ | Initial $x_0$ | Fixed-point function $g(x)$ |
|---|---|---|---|---|
| P1 | $x^3-5x^2+12x-8=0$ | [-0.5, 3] | 2.2 | $x-f(x)/5$ |
| P2 | $e^{-x}-4x=0$ | [0, 1] | 0.5 | $e^{-x}/4$ |
| P3 | $(x-4)^3=0$ | [3, 5.5] | 5.5 | $x-f(x)$ |
| P4 | $\arctan(x+1)=0$ | [-5, 5] | -3 | $x-f(x)$ |

Secant starts from $a,b$; Müller starts from $a,(a+b)/2,b$. The extra Müller run for P1 uses 2, 3 and 4.

## 2. Numerical methods

### Bisection

1. Choose endpoints with opposite signs of $f(a)$ and $f(b)$.
2. Calculate $c=(a+b)/2$.
3. Keep the half-interval in which the sign changes.
4. Repeat until the stopping condition is reached.

### False position (Regula Falsi)

1. Choose a sign-changing interval.
2. Calculate $c=(af(b)-bf(a))/(f(b)-f(a))$.
3. Replace the endpoint with the same function sign as $f(c)$.
4. Repeat until the stopping condition is reached.

### Fixed point

1. Rewrite $f(x)=0$ in the form $x=g(x)$.
2. Choose an initial approximation $x_0$.
3. Calculate $x_{n+1}=g(x_n)$.
4. Repeat. Local convergence is expected when $|g'(x^*)|<1$ near a fixed point $x^*$.

### Secant

1. Choose two initial approximations.
2. Evaluate the function at both points.
3. Calculate the next approximation using the secant formula below.
4. Replace the oldest approximation and repeat.

### Newton–Raphson

1. Choose an initial approximation $x_0$.
2. Evaluate the function and its derivative.
3. Calculate $x_{n+1}=x_n-f(x_n)/f'(x_n)$.
4. Repeat, checking that the derivative is nonzero.

### Müller

1. Choose three initial approximations.
2. Construct a quadratic interpolant through the three function values.
3. Find a root of the quadratic, using the stable formula in Section 5.
4. Keep the three latest approximations and repeat. Complex arithmetic allows complex roots.

## 3. Results

Each cell contains **iterations / final residual / status**. The results are taken from the recorded iteration data. The final step sizes and approximations are given in the appendix.

| Problem | Bisection | False position | Fixed point | Secant | Newton | Müller |
|---|---|---|---|---|---|---|
| P1 | 32 / 2.910e-9 / converged | 32 / 3.114e-9 / converged | 5 / 0 / converged | 8 / 3.553e-15 / converged | 5 / 0 / converged | 6 / 3.553e-15 / converged |
| P2 | 30 / 3.903e-9 / converged | 7 / 2.069e-12 / converged | 14 / 2.706e-10 / converged | 5 / 1.110e-16 / converged | 4 / 1.110e-16 / converged | 4 / 1.110e-16 / converged |
| P3 | 32 / 4.260e-29 / converged | 200 / 3.563e-4 / max_iter | 5 / 1.061e+54 / diverged | 69 / 1.377e-26 / converged | 51 / 3.858e-27 / converged | 64 / 7.342e-27 / converged |
| P4 | 34 / 3.492e-10 / converged | 7 / 0 / converged | 5 / 0 / converged | 12 / 0 / converged | 6 / 1.571e+0 / diverged | 12 / 1.571e+0 / diverged |

## 4. Analysis and convergence graphs

The graphs should show iteration number on the horizontal axis and $|x_{n+1}-x_n|$ on the logarithmic vertical axis, with one curve for each method. Missing first steps and zero steps are not plotted on the logarithmic scale.

### P1 — Polynomial equation

The equation can be factored as $(x-1)(x^2-4x+8)=0$. Its roots are 1 and $2\pm2i$.

All six standard runs converged to the real root 1. Fixed point and Newton were the fastest in iteration count (5 each), followed by Müller (6) and Secant (8). Bisection and false position both needed 32 iterations. Fixed point was fast because $g'(1)=0$ for the chosen function.

In the additional Müller run, the initial points 2, 3 and 4 produced the complex root $2-2i$ in 8 iterations, with residual $7.105\times10^{-15}$. This shows that the choice of initial points can change which root is found.

<!-- TODO: Insert P1.png here. -->
**<img width="2700" height="1650" alt="P1" src="https://github.com/user-attachments/assets/e80c5723-fd3f-40d0-86f8-48f475a7106c" />
<img width="1135" height="722" alt="image" src="https://github.com/user-attachments/assets/27ad726c-92b9-4b45-987e-1bfb67b69909" />

**

*Figure 1. Convergence of the six methods for P1.*

### P2 — Exponential equation

The root is approximately 0.20388835470224. Every method converged. Newton and Müller needed only 4 iterations; Secant needed 5 and false position needed 7. Fixed point needed 14 iterations and bisection needed 30.

Secant and false position have the same first approximation, 0.21588385. However, false position keeps the sign-changing interval [0, 0.21588385], while Secant uses the latest two points, 1 and 0.21588385. Their second approximations are 0.20410563 and 0.20322482 respectively. This explains why they follow different paths even though their interpolation formula is the same.

<!-- TODO: Insert P2.png here. -->
**<img width="2700" height="1650" alt="P2" src="https://github.com/user-attachments/assets/b33c9bb7-bdcd-4440-9001-50ea98b78579" />
**

*Figure 2. Convergence of the six methods for P2.*

### P3 — Multiple root

The equation $(x-4)^3=0$ has a triple root at 4. The derivative is zero at the root, so the open methods lose their usual fast convergence.

For Newton's method,

$$x_{n+1}=x_n-\frac{(x_n-4)^3}{3(x_n-4)^2}=4+\frac{2}{3}(x_n-4).$$

The error is multiplied by $2/3$ each iteration, so convergence is linear. Newton needed 51 iterations, Secant 69 and Müller 64. Bisection was fastest among the converged methods (32 iterations).

False position reached the limit of 200 iterations because one endpoint remained nearly unchanged while the other moved slowly toward the root. Fixed point diverged: with $e=x-4$, the iteration is $e_{n+1}=e_n-e_n^3$, starting at $e_0=1.5$.

A very small residual does not necessarily mean an equally small error in the root. For example, Newton's final error is approximately $1.57\times10^{-9}$ but its residual is only $3.86\times10^{-27}$ because the residual is the cube of the error.

<!-- TODO: Insert P3.png here. -->
**<img width="2700" height="1650" alt="P3" src="https://github.com/user-attachments/assets/ee3eec75-f42c-40e8-a032-469be3a75330" />
**

*Figure 3. Convergence and unsuccessful runs for P3.*

### P4 — Arctangent equation

The root is -1. Fixed point converged in 5 iterations, false position in 7, Secant in 12 and bisection in 34.

Newton diverged from the given starting point $x_0=-3$. The function becomes flat far from the root because $f'(x)=1/(1+(x+1)^2)$. The first Newton step jumps to approximately 2.536 and the next to approximately -14.951. As the derivative becomes smaller, the steps become larger. Müller also diverged with the specified initial points because it does not maintain a bracket.

Bisection remained reliable because the original interval has opposite function signs and the function is continuous.

<!-- TODO: Insert P4.png here. -->
**<img width="2700" height="1650" alt="P4" src="https://github.com/user-attachments/assets/37c635b7-07fa-45f9-b88f-b7cd2720e7ea" />
**

*Figure 4. Convergence and divergence for P4.*

## 5. Research: T4 — Secant and Müller methods

### Secant method

The Secant method replaces the derivative in Newton's method with the slope of a straight line through two points. Its next approximation is the intersection of this line with the horizontal axis:

$$x_{n+1}=x_n-\frac{f(x_n)(x_n-x_{n-1})}{f(x_n)-f(x_{n-1})}.$$

~~~mermaid
flowchart LR
    A["Two points on f(x)"] --> B["Secant line"]
    B --> C["Find the line's zero"]
    C --> D["Use the latest two points"]
    D --> B
~~~

Near a simple root, with sufficiently close starting values and suitable smoothness and nondegeneracy conditions, its convergence order is approximately 1.618 (the golden ratio). At multiple roots convergence can become linear [1, 2].

This method performed well on P1 and P2, requiring 8 and 5 iterations respectively. It slowed down to 69 iterations for the triple root in P3, but it still converged in P4 when Newton and Müller failed.

One application is the shooting method for differential equations with boundary conditions. Secant can adjust an unknown initial slope until the solution at the other boundary matches the required value [4].

### Müller method

Müller's method uses a parabola instead of a straight line. The parabola passes through three recent function values. Its zero provides the next approximation.

Let $h_1=x_1-x_0$, $h_2=x_2-x_1$ and

$$d_1=\frac{f(x_1)-f(x_0)}{h_1},\qquad d_2=\frac{f(x_2)-f(x_1)}{h_2}.$$

Then $a=(d_2-d_1)/(h_1+h_2)$, $b=d_2+h_2a$ and $c=f(x_2)$.

$$x_3=x_2-\frac{2c}{b\pm\sqrt{b^2-4ac}}.$$

The sign is selected so that the denominator has the larger absolute value. This reduces cancellation. The square root is calculated using complex arithmetic.

~~~mermaid
flowchart LR
    A["Three points on f(x)"] --> B["Quadratic interpolant"]
    B --> C["Select a root of the quadratic"]
    C --> D["Use the latest three points"]
    D --> B
~~~

For a simple root under suitable local conditions, the method has convergence order approximately 1.839, the positive root of $p^3=p^2+p+1$ [3].

In P1 and P2 it took fewer iterations than Secant. The extra P1 run also found a complex root, which the real-valued Secant implementation cannot obtain. In P3, Müller needed 64 iterations and returned a very small imaginary part. In P4 it diverged, showing that a higher convergence order does not guarantee convergence from arbitrary initial values.

A practical application is finding complex roots of dispersion equations in geophysics, where complex solutions can describe wave velocity and attenuation in seabed materials [5].

### Comparison

| Property | Secant | Müller |
|---|---|---|
| Initial points | 2 | 3 |
| Approximation | Straight line | Quadratic |
| Derivative needed | No | No |
| Local order for simple roots | 1.618 | 1.839 |
| Complex roots | Not in this implementation | Yes |
| Guaranteed convergence | No | No |

Müller has a higher local convergence order, but its interpolation is more complicated. Secant is simpler and converged for every standard problem in this experiment.

## 6. Conclusion

Of the 24 standard runs, 20 converged according to the program's stopping condition. Four runs were unsuccessful. The fastest method depends on the equation and the initial values. No method was the fastest in every case.

| Situation | Suitable method |
|---|---|
| Reliable real root with a sign-changing interval | Bisection |
| Simple root and known derivative | Newton–Raphson |
| No derivative available | Secant |
| Complex roots | Müller |
| A suitable contractive iteration function is known | Fixed point |
| Bracketing with a favorable function shape | False position |

## References

1. Salgado, A. J., and Wise, S. M. (2022). *Classical Numerical Analysis: A Comprehensive Course*, Chapter 15, pp. 419–450. Cambridge University Press. https://doi.org/10.1017/9781108942607.020
2. Díez, P. (2003). A note on the convergence of the secant method for simple and multiple roots. *Applied Mathematics Letters*, 16(8), 1211–1215. https://doi.org/10.1016/S0893-9659(03)90119-4
3. Muller, D. E. (1956). A Method for Solving Algebraic Equations Using an Automatic Computer. *Mathematical Tables and Other Aids to Computation*, 10, 208–215. https://doi.org/10.2307/2001916
4. Jiao, X. (n.d.). *AMS 527: Foundations of Numerical Methods — Lecture 18: Shooting and Finite Difference Methods for BVPs*, slide 12. Stony Brook University. https://www.ams.sunysb.edu/~jiao/teaching/ams527/lectures/18_FDM.pdf
5. Zhang, Y., Wang, Y., Wang, X., Yuan, H., Liu, X., and Zhang, H. (2023). *Dispersion of Scholte wave under horizontally layered viscoelastic seabed*. *Geophysical Journal International*, 235(2), 1712–1724, Section 2.2. https://doi.org/10.1093/gji/ggad332

## Appendix — Detailed results

| Problem | Method | Final approximation | Iterations | Final step | Residual | Status |
|---|---|---:|---:|---:|---:|---|
| P1 | Bisection | 0.9999999994179 | 32 | 8.149e-10 | 2.910e-9 | converged |
| P1 | False position | 1.000000000623 | 32 | 5.932e-10 | 3.114e-9 | converged |
| P1 | Fixed point | 1.000000000000 | 5 | 7.824e-9 | 0 | converged |
| P1 | Secant | 1.000000000000 | 8 | 7.527e-14 | 3.553e-15 | converged |
| P1 | Newton-Raphson | 1.000000000000 | 5 | 9.750e-11 | 0 | converged |
| P1 | Muller | 1.000000000000 | 6 | 1.008e-13 | 3.553e-15 | converged |
| P1 | Muller (extra start) | 2.000000000000 − 2.0000000i | 8 | 5.795e-13 | 7.105e-15 | converged |
| P2 | Bisection | 0.2038883538917 | 30 | 9.313e-10 | 3.903e-9 | converged |
| P2 | False position | 0.2038883547027 | 7 | 2.322e-11 | 2.069e-12 | converged |
| P2 | Fixed point | 0.2038883547584 | 14 | 3.318e-10 | 2.706e-10 | converged |
| P2 | Secant | 0.2038883547022 | 5 | 3.777e-11 | 1.110e-16 | converged |
| P2 | Newton-Raphson | 0.2038883547022 | 4 | 1.017e-12 | 1.110e-16 | converged |
| P2 | Muller | 0.2038883547022 | 4 | 1.162e-10 | 1.110e-16 | converged |
| P3 | Bisection | 4.000000000349 | 32 | 5.821e-10 | 4.260e-29 | converged |
| P3 | False position | 3.929107708554 | 200 | 1.670e-4 | 3.563e-4 | max_iter |
| P3 | Fixed point | -1.01997412e+18 | 5 | 1.020e+18 | 1.061e+54 | diverged |
| P3 | Secant | 3.999999997603 | 69 | 7.783e-10 | 1.377e-26 | converged |
| P3 | Newton-Raphson | 4.000000001568 | 51 | 7.842e-10 | 3.858e-27 | converged |
| P3 | Muller | 4.000000000035 + 1.9432767e-9i | 64 | 9.183e-10 | 7.342e-27 | converged |
| P4 | Bisection | -1.000000000349 | 34 | 5.821e-10 | 3.492e-10 | converged |
| P4 | False position | -1.000000000000 | 7 | 2.220e-16 | 0 | converged |
| P4 | Fixed point | -1.000000000000 | 5 | 1.010e-9 | 0 | converged |
| P4 | Secant | -1.000000000000 | 12 | 9.637e-14 | 0 | converged |
| P4 | Newton-Raphson | -8.59076667e+20 | 6 | 8.591e+20 | 1.571e+0 | diverged |
| P4 | Muller | 5.44012299e+13 | 12 | 5.428e+13 | 1.571e+0 | diverged |

The entries are based on the recorded CSV iteration log, with status inferred from the stopping conditions in the C++ program. Displayed values are rounded. A zero residual means zero in the program's floating-point calculation, not necessarily an exact mathematical equality.

**Source code:** [ConsoleApplication3.cpp](ConsoleApplication3/ConsoleApplication3/ConsoleApplication3.cpp)
<img width="1046" height="558" alt="image" src="https://github.com/user-attachments/assets/6bf0a4b3-fec8-450b-81a4-e84ac1024a6f" />
<img width="1137" height="617" alt="image" src="https://github.com/user-attachments/assets/001599be-62c7-4c8a-ab6b-549a0c9cb546" />
<img width="301" height="547" alt="image" src="https://github.com/user-attachments/assets/eb59a5f0-3af3-431f-a33a-20f0675b20e9" />



