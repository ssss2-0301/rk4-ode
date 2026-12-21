# 期末考作答（Fortran，Cygwin64）

| 題號 | 題目 | 作答 |
|---|---|---|
| 第 1 題 | 寫 Fortran 程式，使用 gaussj 找出 4x4 矩陣的反矩陣，並做驗算 | [q1/](q1/) |
| 第 2 題 | 使用 Runge-Kutta 方法求解二階、三階、四階常微分方程（自行產生題目），並做驗算 | [q2/](q2/) |

兩題的主程式都以 Fortran 77 撰寫，呼叫課程提供的 Numerical Recipes 副程式（第 1 題 `gaussj`，第 2 題 `rkdumb` + `rk4`），於 Cygwin64 (GNU Fortran 14.4.0) 編譯執行。
Numerical Recipes 原始碼有版權，不放在本 repo，編譯時連結課程提供的 `N_Recipe/` 目錄。
題目都從鍵盤或輸入檔讀入，每次都可以帶新的題目進去算。
