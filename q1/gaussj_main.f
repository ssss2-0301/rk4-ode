c     第 1 題: 用 Numerical Recipes 的 gaussj 求 n x n 矩陣的反矩陣並驗算
c     編譯: gfortran -fdefault-real-8 -std=legacy -o gaussj_main
c                    gaussj_main.f ../N_Recipe/gaussj.f
c     執行: ./gaussj_main < matrix.txt   (或 ./gaussj_main 從鍵盤輸入)
c     輸入格式: 第一行 n (n <= 10)，接著 n 行，每行是矩陣的一列
      program gaussj_main
      implicit none
      integer NP,MP
      parameter (NP=10,MP=1)
      real a(NP,NP),ainv(NP,NP),aa(NP,NP),prod(NP,NP)
      real b(NP,MP),xt(NP),err
      integer n,i,j,k

      write(*,*) 'Matrix size n (<= 10) :'
      read(*,*) n
      if (n.lt.1 .or. n.gt.NP) stop 'n out of range'
      write(*,*) 'Give the matrix A, one row per line :'
      do i=1,n
        read(*,*) (a(i,j),j=1,n)
      end do

      write(*,*) '===== Matrix A ====='
      call show(a,n,NP)

c     gaussj 會把 ainv 換成 A^-1 (b 只是右端向量，這裡用不到)
      do i=1,n
        do j=1,n
          ainv(i,j)=a(i,j)
        end do
        b(i,1)=0.
      end do
      call gaussj(ainv,n,NP,b,1,MP)
      write(*,*) '===== Inverse A^-1 (by gaussj) ====='
      call show(ainv,n,NP)

c     驗算 1: A * A^-1 = I
      call matmlt(a,ainv,prod,n,NP)
      write(*,*) '===== Check 1: A * A^-1 (should be I) ====='
      call show(prod,n,NP)
      write(*,'(a,es10.3)') ' max |A*A^-1 - I| = ',errid(prod,n,NP)

c     驗算 2: A^-1 * A = I
      call matmlt(ainv,a,prod,n,NP)
      write(*,*) '===== Check 2: A^-1 * A (should be I) ====='
      call show(prod,n,NP)
      write(*,'(a,es10.3)') ' max |A^-1*A - I| = ',errid(prod,n,NP)

c     驗算 3: 對 A^-1 再做一次 gaussj，應該回到 A
      do i=1,n
        do j=1,n
          aa(i,j)=ainv(i,j)
        end do
      end do
      call gaussj(aa,n,NP,b,1,MP)
      write(*,*) '===== Check 3: (A^-1)^-1 (should be A) ====='
      call show(aa,n,NP)
      err=0.
      do i=1,n
        do j=1,n
          err=max(err,abs(aa(i,j)-a(i,j)))
        end do
      end do
      write(*,'(a,es10.3)') ' max |(A^-1)^-1 - A| = ',err

c     驗算 4: 設 x = (1,2,...,n)，b = A x，用 gaussj 解 A x = b
      do i=1,n
        xt(i)=i
      end do
      do i=1,n
        b(i,1)=0.
        do k=1,n
          b(i,1)=b(i,1)+a(i,k)*xt(k)
        end do
        do j=1,n
          aa(i,j)=a(i,j)
        end do
      end do
      write(*,*) '===== Check 4: solve A x = b, b = A*(1,2,...,n) ====='
      write(*,'(a,10f12.6)') ' b        = ',(b(i,1),i=1,n)
      call gaussj(aa,n,NP,b,1,MP)
      write(*,'(a,10f12.6)') ' x solved = ',(b(i,1),i=1,n)
      err=0.
      do i=1,n
        err=max(err,abs(b(i,1)-xt(i)))
      end do
      write(*,'(a,es10.3)') ' max |x - xtrue| = ',err

      contains

c     |M - I| 的最大值
      real function errid(m,n,np)
      integer n,np,i,j
      real m(np,np),d
      errid=0.
      do i=1,n
        do j=1,n
          d=m(i,j)
          if (i.eq.j) d=d-1.
          errid=max(errid,abs(d))
        end do
      end do
      end function errid

      end

c     印出 n x n 矩陣
      subroutine show(m,n,np)
      integer n,np,i,j
      real m(np,np)
      do i=1,n
        write(*,'(10f14.8)') (m(i,j),j=1,n)
      end do
      end

c     C = A * B
      subroutine matmlt(a,b,c,n,np)
      integer n,np,i,j,k
      real a(np,np),b(np,np),c(np,np)
      do i=1,n
        do j=1,n
          c(i,j)=0.
          do k=1,n
            c(i,j)=c(i,j)+a(i,k)*b(k,j)
          end do
        end do
      end do
      end
