! 第 2 題：用四階 Runge-Kutta (rk4) 解二階、三階、四階常微分方程，並做驗算
! rk4 採 Numerical Recipes 的呼叫方式：call rk4(y, dydx, n, x, h, yout, derivs)
!
! 可輸入的題目形式 (n = 2, 3, 4 階，常係數線性 ODE)：
!   y^(n) + c(n-1) y^(n-1) + ... + c(1) y' + c(0) y = f(x)
!   f(x) = p0 + p1 x + p2 x^2 + q e^(r x) + s sin(w x) + t cos(w x)
! 編譯: gfortran -O2 -Wall -o rk4_ode rk4_ode.f90
! 執行: ./rk4_ode            (依提示從鍵盤輸入題目)
!       ./rk4_ode < ode2.txt  (從檔案讀入題目)

module ode_problem
  implicit none
  integer :: nord, iexact
  real(8) :: c(0:3), p0, p1, p2, q, r, s, w, t
contains

  ! 右端 f(x)
  real(8) function force(x)
    real(8), intent(in) :: x
    force = p0 + p1*x + p2*x*x + q*exp(r*x) + s*sin(w*x) + t*cos(w*x)
  end function force

  ! 把 n 階 ODE 化成一階聯立：y(1)=y, y(2)=y', ..., y(n)=y^(n-1)
  subroutine derivs(x, y, dydx)
    real(8), intent(in) :: x, y(:)
    real(8), intent(out) :: dydx(:)
    integer :: k
    do k = 1, nord - 1
       dydx(k) = y(k+1)
    end do
    dydx(nord) = force(x)
    do k = 0, nord - 1
       dydx(nord) = dydx(nord) - c(k) * y(k+1)
    end do
  end subroutine derivs

  ! 範例題的解析解 (iexact = 0 表示沒有解析解，只做步長減半驗算)
  real(8) function exact(x)
    real(8), intent(in) :: x
    select case (iexact)
    case (1);  exact = 3d0*exp(-x) - exp(-2d0*x) + exp(x)
    case (2);  exact = cos(2d0*x) + sin(2d0*x) + x*x
    case (3);  exact = cos(x) + sin(2d0*x) + x*x
    case default; exact = 0d0
    end select
  end function exact

end module ode_problem

module nr_rk4
  implicit none
contains

  ! 四階 Runge-Kutta 推進一步 (Numerical Recipes 呼叫方式)
  ! 已知 x 處的 y 與 dydx，求 x+h 處的 yout
  subroutine rk4(y, dydx, n, x, h, yout, derivs)
    integer, intent(in) :: n
    real(8), intent(in) :: y(n), dydx(n), x, h
    real(8), intent(out) :: yout(n)
    interface
       subroutine derivs(x, y, dydx)
         real(8), intent(in) :: x, y(:)
         real(8), intent(out) :: dydx(:)
       end subroutine derivs
    end interface
    real(8) :: hh, h6, xh, dym(n), dyt(n), yt(n)

    hh = h * 0.5d0
    h6 = h / 6d0
    xh = x + hh
    yt = y + hh * dydx               ! k1
    call derivs(xh, yt, dyt)         ! k2
    yt = y + hh * dyt
    call derivs(xh, yt, dym)         ! k3
    yt = y + h * dym
    dym = dyt + dym
    call derivs(x + h, yt, dyt)      ! k4
    yout = y + h6 * (dydx + dyt + 2d0 * dym)
  end subroutine rk4

end module nr_rk4

program rk4_ode
  use ode_problem
  use nr_rk4
  implicit none
  integer, parameter :: MAXSTEP = 100000
  real(8) :: y0(4), x0, xend, h, err, maxerr, d1, d2
  real(8), allocatable :: g1(:), g2(:), g3(:)
  integer :: nb

  ! ---- 讀入題目 ----
  print '(a)', 'Order n of the ODE (2, 3 or 4):'
  read(*,*) nord
  if (nord < 2 .or. nord > 4) stop 'order must be 2, 3 or 4'
  c = 0d0
  print '(a)', 'Coefficients c(0) ... c(n-1)  of  y^(n) + ... + c(1) y'' + c(0) y = f(x):'
  read(*,*) c(0:nord-1)
  print '(a)', 'f(x) = p0 + p1 x + p2 x^2 + q e^(r x) + s sin(w x) + t cos(w x)'
  print '(a)', 'Enter p0 p1 p2:'
  read(*,*) p0, p1, p2
  print '(a)', 'Enter q r:'
  read(*,*) q, r
  print '(a)', 'Enter s w t:'
  read(*,*) s, w, t
  print '(a)', 'Initial values y(x0), y''(x0), ... (n values):'
  read(*,*) y0(1:nord)
  print '(a)', 'Enter x0 xend h:'
  read(*,*) x0, xend, h
  print '(a)', 'Exact solution id (0 = none, 1-3 = sample problems):'
  read(*,*) iexact

  ! ---- 列出題目 ----
  print '(a)', '=========================================================='
  print '(a,i0)', 'ODE order n = ', nord
  print '(a,4f9.3)', 'c(0..n-1)   = ', c(0:nord-1)
  print '(a,3f9.3)', 'p0 p1 p2    = ', p0, p1, p2
  print '(a,2f9.3)', 'q r         = ', q, r
  print '(a,3f9.3)', 's w t       = ', s, w, t
  print '(a,4f9.3)', 'initial     = ', y0(1:nord)
  print '(a,3f9.3)', 'x0 xend h   = ', x0, xend, h

  nb = nint((xend - x0) / h)
  if (nb < 1 .or. 4*nb > MAXSTEP) stop 'bad x0, xend or h'
  allocate(g1(0:nb), g2(0:nb), g3(0:nb))

  ! ---- 用步長 h 求解並列表 ----
  call solve(1, .true., g1, maxerr)

  ! ---- 驗算：步長減半 (h, h/2, h/4)，在 h 的格點上比較 ----
  ! RK4 為四階方法，max|y_h - y_h/2| / max|y_h/2 - y_h/4| 應約為 2^4 = 16
  call solve(2, .false., g2, err)
  call solve(4, .false., g3, err)
  d1 = maxval(abs(g1 - g2))
  d2 = maxval(abs(g2 - g3))
  print '(a)', '----- Check: step halving (max difference on the grid) -----'
  print '(a,f8.5,a,f8.5,a,es10.3)', '  h = ', h, ' vs ', h/2d0, ' : max|diff| = ', d1
  print '(a,f8.5,a,f8.5,a,es10.3)', '  h = ', h/2d0, ' vs ', h/4d0, ' : max|diff| = ', d2
  print '(a,f8.3,a,f6.2)', '  ratio = ', d1 / d2, '   order p = log2(ratio) = ', log(d1/d2)/log(2d0)
  print '(a,es10.3)', '  estimated error of y_h (Richardson) = ', d1 * 16d0 / 15d0
  if (iexact > 0) then
     print '(a,es10.3)', '----- Check: max |RK4 - exact| on the grid = ', maxerr
  end if

contains

  ! 以步長 h/sub 從 x0 解到 xend，把 h 格點上的 y 存到 g；table = .true. 時列表輸出
  subroutine solve(sub, table, g, maxerr)
    integer, intent(in) :: sub
    logical, intent(in) :: table
    real(8), intent(out) :: g(0:), maxerr
    real(8) :: x, y(4), dydx(4), yout(4), hs
    integer :: k, steps, every

    hs = h / sub
    steps = nb * sub
    g(0) = y0(1)
    every = max(1, steps / 10)
    x = x0
    y(1:nord) = y0(1:nord)
    maxerr = 0d0
    if (table) then
       if (iexact > 0) then
          print '(a6,a18,a18,a12)', 'x', 'RK4 y', 'exact y', 'abs error'
          print '(f6.2,2f18.10,es12.3)', x, y(1), exact(x), 0d0
       else
          print '(a6,a18)', 'x', 'RK4 y'
          print '(f6.2,f18.10)', x, y(1)
       end if
    end if
    do k = 1, steps
       call derivs(x, y(1:nord), dydx(1:nord))
       call rk4(y(1:nord), dydx(1:nord), nord, x, hs, yout(1:nord), derivs)
       y(1:nord) = yout(1:nord)
       x = x0 + k * hs
       if (mod(k, sub) == 0) g(k / sub) = y(1)
       if (iexact > 0) maxerr = max(maxerr, abs(y(1) - exact(x)))
       if (table .and. mod(k, every) == 0 .and. sub == 1) then
          if (iexact > 0) then
             print '(f6.2,2f18.10,es12.3)', x, y(1), exact(x), abs(y(1) - exact(x))
          else
             print '(f6.2,f18.10)', x, y(1)
          end if
       end if
    end do
  end subroutine solve

end program rk4_ode
