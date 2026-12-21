# 第 2 題：Fortran 使用 Runge-Kutta 法解二階、三階、四階常微分方程並驗算

主程式以 Fortran 77 撰寫，依照課程範例的寫法，呼叫課程提供的 Numerical Recipes 副程式 `rkdumb.f`（內部呼叫 `rk4.f`）：`call rkdumb(vstart, nvar, x1, x2, nstep, my_derivs)`，結果放在 `COMMON /path/ xx, y`，由使用者提供 `my_derivs`。於 Cygwin64 (GNU Fortran 14.4.0) 編譯執行。
題目從鍵盤或檔案讀入，每次都可以帶新的題目進去算。

> Numerical Recipes 原始碼有版權，不放在本 repo；編譯時連結課程提供的 `N_Recipe/rkdumb.f`、`N_Recipe/rk4.f`。

| 檔案 | 說明 |
|---|---|
| [rk_ode.f](rk_ode.f) | 主程式、`my_derivs`、解析解 |
| [ode2.txt](ode2.txt)、[ode3.txt](ode3.txt)、[ode4.txt](ode4.txt) | 二、三、四階題目輸入檔 |
| [result.txt](result.txt) | Cygwin64 執行結果 |

## 一、方法

可輸入的題目形式（n = 2、3、4 階常係數線性 ODE）：

```
y^(n) + c(n-1) y^(n-1) + ... + c(1) y' + c(0) y = f(x)
f(x) = p0 + p1 x + p2 x^2 + q e^(r x) + s sin(w x) + t cos(w x)
```

令 y₁ = y, y₂ = y′, …, yₙ = y⁽ⁿ⁻¹⁾，化成一階聯立方程（`my_derivs`），交給 `rkdumb` 以固定步長 h = (x2 − x1)/nstep 呼叫 `rk4` 推進：

```
k1 = f(x, y)
k2 = f(x + h/2, y + h k1/2)
k3 = f(x + h/2, y + h k2/2)
k4 = f(x + h,   y + h k3)
y(x+h) = y + h/6 (k1 + 2k2 + 2k3 + k4)
```

## 二、自行產生的題目

先決定解析解，再反推方程式與初始條件：

| 階數 | 題目 | 解析解 |
|---|---|---|
| 二階 | y″ + 3y′ + 2y = 6eˣ，y(0)=3，y′(0)=0 | y = 3e⁻ˣ − e⁻²ˣ + eˣ |
| 三階 | y‴ + 4y′ = 8x，y(0)=1，y′(0)=2，y″(0)=−2 | y = cos2x + sin2x + x² |
| 四階 | y⁽⁴⁾ + 5y″ + 4y = 4x² + 10，y(0)=1，y′(0)=2，y″(0)=1，y‴(0)=−8 | y = cos x + sin2x + x² |

解析解代回驗證：
- 二階：y″ + 3y′ + 2y 中，e⁻ˣ 係數 3 − 9 + 6 = 0，e⁻²ˣ 係數 −4 + 6 − 2 = 0，eˣ 係數 1 + 3 + 2 = 6 ✓；y(0) = 3，y′(0) = 0 ✓
- 三階：y‴ + 4y′ = (8sin2x − 8cos2x) + (−8sin2x + 8cos2x + 8x) = 8x ✓；y(0)=1，y′(0)=2，y″(0)=−2 ✓
- 四階：y⁽⁴⁾ + 5y″ + 4y 中，cos x 係數 1 − 5 + 4 = 0，sin2x 係數 16 − 20 + 4 = 0，其餘 4x² + 10 ✓；初始條件 ✓

## 三、結果與驗算 (h = 0.1，區間 [0, 2])

| 階數 | RK4 與解析解的最大誤差 | 步長減半誤差比值 | 收斂階數 p | Richardson 誤差估計 |
|---|---|---|---|---|
| 二階 | 3.567×10⁻⁵ | 16.745 | 4.07 | 3.578×10⁻⁵ |
| 三階 | 5.076×10⁻⁵ | 16.453 | 4.04 | 5.085×10⁻⁵ |
| 四階 | 4.954×10⁻⁵ | 16.374 | 4.03 | 4.964×10⁻⁵ |

驗算方式：
1. **與解析解比對**：三題的最大誤差都在 10⁻⁵ 等級。
2. **步長減半**（沒有解析解的題目也能用）：用 h、h/2、h/4 各算一次，max|y_h − y_h/2| ÷ max|y_h/2 − y_h/4| ≈ 16 = 2⁴，證實 RK4 為四階方法。
3. **Richardson 誤差估計** ≈ 實際誤差，兩種驗算一致。

## 四、Cygwin64 截圖

程式碼第 1–48 行：

![](q2_code_1.png)

程式碼第 49–96 行：

![](q2_code_2.png)

程式碼第 97–144 行：

![](q2_code_3.png)

二階題（含編譯）：

![](q2_run_order2.png)

三階題：

![](q2_run_order3.png)

四階題：

![](q2_run_order4.png)

## 五、執行方式 (Cygwin64)

```bash
gfortran -fdefault-real-8 -std=legacy -o rk_ode rk_ode.f ../N_Recipe/rkdumb.f ../N_Recipe/rk4.f
./rk_ode < ode2.txt
```

換題目時，改輸入檔或直接執行 `./rk_ode` 從鍵盤輸入；沒有解析解時，exact solution id 填 0，程式會用步長減半驗算。
rkdumb 最多存 200 個點，步長減半要算到 4×nstep，所以 nstep ≤ 49。
`-fdefault-real-8` 讓所有 REAL（含 NR 副程式）以雙精度計算，程式碼不用改；`-std=legacy` 允許 NR 裡的 `pause` 敘述。
