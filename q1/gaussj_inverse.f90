! 第 1 題：用 gaussj (Gauss-Jordan 消去法，全主元) 求 n x n 矩陣的反矩陣，並做驗算
! gaussj 採 Numerical Recipes 的呼叫方式：call gaussj(a, n, np, b, m, mp)
! 編譯: gfortran -O2 -Wall -o gaussj_inverse gaussj_inverse.f90
! 執行: ./gaussj_inverse            (依提示從鍵盤輸入題目)
!       ./gaussj_inverse < matrix.txt (從檔案讀入題目)
program gaussj_inverse
  implicit none
  integer, parameter :: NP = 10, MP = 1
  real(8) :: a(NP,NP), ainv(NP,NP), aback(NP,NP), prod(NP,NP), eye(NP,NP)
  real(8) :: b(NP,MP), xtrue(NP)
  integer :: n, i

  ! ---- 讀入題目 ----
  print '(a)', 'Enter matrix size n (n <= 10):'
  read(*,*) n
  if (n < 1 .or. n > NP) stop 'n out of range'
  print '(a,i0,a)', 'Enter the ', n, ' rows of A (one row per line):'
  do i = 1, n
     read(*,*) a(i,1:n)
  end do

  eye = 0d0
  do i = 1, n
     eye(i,i) = 1d0
  end do

  print '(a)', '===== Matrix A ====='
  call show(a, n)

  ! ---- 求反矩陣：gaussj 會把 ainv 就地換成 A^-1 ----
  ainv = a
  b = 0d0
  call gaussj(ainv, n, NP, b, 1, MP)
  print '(a)', '===== Inverse A^-1 (by gaussj) ====='
  call show(ainv, n)

  ! ---- 驗算 1：A * A^-1 = I ----
  prod(1:n,1:n) = matmul(a(1:n,1:n), ainv(1:n,1:n))
  print '(a)', '===== Check 1: A * A^-1 (should be I) ====='
  call show(prod, n)
  print '(a,es10.3)', 'max |A*A^-1 - I| = ', maxval(abs(prod(1:n,1:n) - eye(1:n,1:n)))

  ! ---- 驗算 2：A^-1 * A = I ----
  prod(1:n,1:n) = matmul(ainv(1:n,1:n), a(1:n,1:n))
  print '(a)', '===== Check 2: A^-1 * A (should be I) ====='
  call show(prod, n)
  print '(a,es10.3)', 'max |A^-1*A - I| = ', maxval(abs(prod(1:n,1:n) - eye(1:n,1:n)))

  ! ---- 驗算 3：再對 A^-1 做 gaussj，應回到 A ----
  aback = ainv
  call gaussj(aback, n, NP, b, 1, MP)
  print '(a)', '===== Check 3: (A^-1)^-1 (should be A) ====='
  call show(aback, n)
  print '(a,es10.3)', 'max |(A^-1)^-1 - A| = ', maxval(abs(aback(1:n,1:n) - a(1:n,1:n)))

  ! ---- 驗算 4：設 x = (1,2,...,n)，b = A x，用 gaussj 解 A x = b 應得回 x ----
  do i = 1, n
     xtrue(i) = dble(i)
  end do
  b(1:n,1) = matmul(a(1:n,1:n), xtrue(1:n))
  print '(a)', '===== Check 4: solve A x = b with b = A*(1,2,...,n) ====='
  print '(a,10f12.6)', 'b        = ', b(1:n,1)
  aback = a
  call gaussj(aback, n, NP, b, 1, MP)
  print '(a,10f12.6)', 'x solved = ', b(1:n,1)
  print '(a,es10.3)', 'max |x - xtrue| = ', maxval(abs(b(1:n,1) - xtrue(1:n)))

contains

  subroutine show(m, n)
    real(8), intent(in) :: m(:,:)
    integer, intent(in) :: n
    integer :: r
    do r = 1, n
       print '(10f14.8)', m(r,1:n)
    end do
  end subroutine show

end program gaussj_inverse

! Gauss-Jordan 消去法 (全主元)，Numerical Recipes 呼叫方式
! a(np,np) 的前 n x n 為係數矩陣，b(np,mp) 的前 n x m 為右端向量
! 輸出時 a 換成 A^-1，b 換成對應的解 A^-1 * b
subroutine gaussj(a, n, np, b, m, mp)
  implicit none
  integer, intent(in) :: n, np, m, mp
  real(8), intent(inout) :: a(np,np), b(np,mp)
  integer, parameter :: NMAX = 50
  integer :: ipiv(NMAX), indxr(NMAX), indxc(NMAX)
  integer :: i, j, k, l, irow, icol
  real(8) :: big, piv, dum, tmp

  ipiv(1:n) = 0
  irow = 0
  icol = 0
  do i = 1, n
     ! 在還沒當過主元的列與行中，找絕對值最大的元素當主元
     big = 0d0
     do j = 1, n
        if (ipiv(j) /= 1) then
           do k = 1, n
              if (ipiv(k) == 0) then
                 if (abs(a(j,k)) >= big) then
                    big = abs(a(j,k))
                    irow = j
                    icol = k
                 end if
              end if
           end do
        end if
     end do
     ipiv(icol) = ipiv(icol) + 1

     ! 列交換，把主元換到對角線 a(icol,icol)
     if (irow /= icol) then
        do l = 1, n
           tmp = a(irow,l);  a(irow,l) = a(icol,l);  a(icol,l) = tmp
        end do
        do l = 1, m
           tmp = b(irow,l);  b(irow,l) = b(icol,l);  b(icol,l) = tmp
        end do
     end if
     indxr(i) = irow
     indxc(i) = icol
     if (a(icol,icol) == 0d0) stop 'gaussj: singular matrix'

     ! 主元列除以主元
     piv = 1d0 / a(icol,icol)
     a(icol,icol) = 1d0
     a(icol,1:n) = a(icol,1:n) * piv
     b(icol,1:m) = b(icol,1:m) * piv

     ! 用主元列消去其他列的同一行
     do l = 1, n
        if (l /= icol) then
           dum = a(l,icol)
           a(l,icol) = 0d0
           a(l,1:n) = a(l,1:n) - a(icol,1:n) * dum
           b(l,1:m) = b(l,1:m) - b(icol,1:m) * dum
        end if
     end do
  end do

  ! 依相反順序做行交換，還原成正確的反矩陣
  do l = n, 1, -1
     if (indxr(l) /= indxc(l)) then
        do k = 1, n
           tmp = a(k,indxr(l));  a(k,indxr(l)) = a(k,indxc(l));  a(k,indxc(l)) = tmp
        end do
     end if
  end do
end subroutine gaussj
