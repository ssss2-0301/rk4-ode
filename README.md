# 期末考作答（Fortran，Cygwin64）

| 題號 | 題目 | 作答 |
|---|---|---|
| 第 1 題 | 寫 Fortran 程式，使用 gaussj 找出 4x4 矩陣的反矩陣，並做驗算 | [q1/](q1/) |
| 第 2 題 | 使用 Runge-Kutta 方法求解二階、三階、四階常微分方程（自行產生題目），並做驗算 | [q2/](q2/) |

兩題都是 Fortran 90 程式，`gaussj` 與 `rk4` 採 Numerical Recipes 的呼叫方式，於 Cygwin64 (GNU Fortran 14.4.0) 編譯執行。
題目都從鍵盤或輸入檔讀入，每次都可以帶新的題目進去算。
