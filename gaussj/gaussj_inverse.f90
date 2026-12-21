! 使用 Gauss-Jordan 消去法 (gaussj, 全主元) 求 4x4 矩陣的反矩陣，並做驗算
! 編譯: gfortran -O2 -Wall -o gaussj_inverse gaussj_inverse.f90
program gaussj_inverse
  implicit none
  integer, parameter :: n = 4
  real(8) :: a(n,n), ainv(n,n), aback(n,n), prod(n,n), eye(n,n)
  real(8) :: b(n,1), x(n,1), xtrue(n)
  integer :: i

  ! 自訂 4x4 矩陣 (依列輸入)
  a = reshape([ 4d0, -2d0,  1d0,  3d0, &
                3d0,  6d0, -4d0,  2d0, &
                2d0,  1d0,  8d0, -5d0, &
                1d0, -3d0,  2d0,  7d0 ], [n,n], order=[2,1])

  eye = 0d0
  do i = 1, n
     eye(i,i) = 1d0
  end do

  print '(a)', '===== Matrix A ====='
  call show(a)

  ! 求反矩陣: gaussj 會把 a 就地換成 A^-1
  ainv = a
  b(:,1) = 0d0
  call gaussj(ainv, n, b, 1)
  print '(a)', '===== Inverse A^-1 (by gaussj) ====='
  call show(ainv)

  ! 驗算 1: A * A^-1 = I
  prod = matmul(a, ainv)
  print '(a)', '===== Check 1: A * A^-1 (should be I) ====='
  call show(prod)
  print '(a,es10.3)', 'max |A*A^-1 - I| = ', maxval(abs(prod - eye))

  ! 驗算 2: A^-1 * A = I
  prod = matmul(ainv, a)
  print '(a)', '===== Check 2: A^-1 * A (should be I) ====='
  call show(prod)
  print '(a,es10.3)', 'max |A^-1*A - I| = ', maxval(abs(prod - eye))

  ! 驗算 3: 再對 A^-1 求反矩陣，應回到 A
  aback = ainv
  call gaussj(aback, n, b, 1)
  print '(a)', '===== Check 3: (A^-1)^-1 (should be A) ====='
  call show(aback)
  print '(a,es10.3)', 'max |(A^-1)^-1 - A| = ', maxval(abs(aback - a))

  ! 驗算 4: 設 x = (1,2,3,4)，b = A x，用 gaussj 解 A x = b 應得回 x
  xtrue = [1d0, 2d0, 3d0, 4d0]
  b(:,1) = matmul(a, xtrue)
  x = b
  aback = a
  call gaussj(aback, n, x, 1)
  print '(a)', '===== Check 4: solve A x = b, b = A*(1,2,3,4) ====='
  print '(a,4f12.6)', 'b        = ', b(:,1)
  print '(a,4f12.6)', 'x solved = ', x(:,1)
  print '(a,es10.3)', 'max |x - xtrue| = ', maxval(abs(x(:,1) - xtrue))

contains

  subroutine show(m)
    real(8), intent(in) :: m(:,:)
    integer :: r
    do r = 1, size(m,1)
       print '(4f14.8)', m(r,:)
    end do
  end subroutine show

  ! Gauss-Jordan 消去法 (全主元)
  ! 輸入 a(n,n) 與右端 b(n,m)；輸出時 a 換成 A^-1，b 換成 A^-1 * b
  subroutine gaussj(a, n, b, m)
    integer, intent(in) :: n, m
    real(8), intent(inout) :: a(n,n), b(n,m)
    integer :: ipiv(n), indxr(n), indxc(n)
    integer :: i, j, k, l, irow, icol
    real(8) :: big, piv, dum, tmp(max(n,m))

    ipiv = 0
    irow = 0
    icol = 0
    do i = 1, n
       ! 在尚未當過主元的列、行中找絕對值最大的元素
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

       ! 把主元換到對角線 (列交換)
       if (irow /= icol) then
          tmp(1:n) = a(irow,:);  a(irow,:) = a(icol,:);  a(icol,:) = tmp(1:n)
          tmp(1:m) = b(irow,:);  b(irow,:) = b(icol,:);  b(icol,:) = tmp(1:m)
       end if
       indxr(i) = irow
       indxc(i) = icol
       if (a(icol,icol) == 0d0) stop 'gaussj: singular matrix'

       ! 主元列除以主元
       piv = 1d0 / a(icol,icol)
       a(icol,icol) = 1d0
       a(icol,:) = a(icol,:) * piv
       b(icol,:) = b(icol,:) * piv

       ! 消去其他列
       do l = 1, n
          if (l /= icol) then
             dum = a(l,icol)
             a(l,icol) = 0d0
             a(l,:) = a(l,:) - a(icol,:) * dum
             b(l,:) = b(l,:) - b(icol,:) * dum
          end if
       end do
    end do

    ! 依列交換的相反順序做行交換，還原反矩陣
    do l = n, 1, -1
       if (indxr(l) /= indxc(l)) then
          tmp(1:n) = a(:,indxr(l))
          a(:,indxr(l)) = a(:,indxc(l))
          a(:,indxc(l)) = tmp(1:n)
       end if
    end do
  end subroutine gaussj

end program gaussj_inverse
