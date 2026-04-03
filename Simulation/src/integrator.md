## 4. RK4 integration

The 4th-order Runge–Kutta method advances the state by one step $dt$ using four evaluations of
the derivative:

$$k_1 = f(y_n), \quad k_2 = f\!\left(y_n + \tfrac{dt}{2}k_1\right), \quad
  k_3 = f\!\left(y_n + \tfrac{dt}{2}k_2\right), \quad k_4 = f(y_n + dt\, k_3)$$

$$y_{n+1} = y_n + \frac{dt}{6}\bigl(k_1 + 2k_2 + 2k_3 + k_4\bigr)$$

Local truncation error is $\mathcal{O}(dt^5)$; global error is $\mathcal{O}(dt^4)$.