c     第 2 題: 用 Numerical Recipes 的 rkdumb (內部呼叫 rk4) 解二、三、
c     四階常微分方程，並做驗算
c     編譯: gfortran -fdefault-real-8 -std=legacy -o rk_ode rk_ode.f
c                    ../N_Recipe/rkdumb.f ../N_Recipe/rk4.f
c     執行: ./rk_ode < ode2.txt   (或 ./rk_ode 從鍵盤輸入)
c
c     可輸入的題目 (n = 2, 3, 4 階常係數線性 ODE):
c       y^(n) + c(n-1) y^(n-1) + ... + c(1) y' + c(0) y = f(x)
c       f(x) = p0 + p1 x + p2 x^2 + q e^(r x) + s sin(w x) + t cos(w x)
      program rk_ode
      implicit none
      integer NMAX,NSTPMX
      parameter (NMAX=50,NSTPMX=200)
      real xx(NSTPMX),y(NMAX,NSTPMX)
      common /path/ xx,y
      integer nord,iexact
      real c(0:3),p(0:2),q,r,s,w,t
      common /odepar/ c,p,q,r,s,w,t,nord,iexact
      external my_derivs
      real exact
      real vstart(4),x1,x2,y1(NSTPMX),y2(NSTPMX),y3(NSTPMX)
      real err,d1,d2
      integer nstep,i,k,every

c     ---- 讀入題目 ----
      write(*,*) 'Order n of the ODE (2, 3 or 4) :'
      read(*,*) nord
      if (nord.lt.2 .or. nord.gt.4) stop 'order must be 2, 3 or 4'
      do i=0,3
        c(i)=0.
      end do
      write(*,*) 'Coefficients c(0) ... c(n-1) :'
      read(*,*) (c(i),i=0,nord-1)
      write(*,*) 'f(x) = p0 + p1 x + p2 x^2 + q e^(rx) + s sin(wx)',
     &           ' + t cos(wx)'
      write(*,*) 'Give p0 p1 p2 :'
      read(*,*) p(0),p(1),p(2)
      write(*,*) 'Give q r :'
      read(*,*) q,r
      write(*,*) 'Give s w t :'
      read(*,*) s,w,t
      do i=1,nord
        write(*,'(a,i1,a)') ' Give the initial value y',i,'(x1) :'
        read(*,*) vstart(i)
      end do
      write(*,*) 'Type in initial and final values of x :'
      read(*,*) x1,x2
      write(*,*) 'How many steps ? (<= 49, step halving needs 4x)'
      read(*,*) nstep
      if (nstep.lt.1 .or. 4*nstep.gt.NSTPMX-1) stop 'bad nstep'
      write(*,*) 'Exact solution id (0 = none, 1-3 = samples) :'
      read(*,*) iexact

c     ---- 用 rkdumb 求解 (步長 h = (x2-x1)/nstep) ----
      call rkdumb(vstart,nord,x1,x2,nstep,my_derivs)
      write(*,*) 'RK routine has completed.'
      do k=1,nstep+1
        y1(k)=y(1,k)
      end do

c     ---- 列表 ----
      write(*,'(a,i2,a,f8.4)') ' ODE order n =',nord,
     &     '    h =',(x2-x1)/nstep
      every=max(1,nstep/10)
      err=0.
      if (iexact.gt.0) then
        write(*,'(a6,a18,a18,a12)') 'x','RK4 y','exact y','abs error'
      else
        write(*,'(a6,a18)') 'x','RK4 y'
      end if
      do k=1,nstep+1
        if (iexact.gt.0) err=max(err,abs(y1(k)-exact(xx(k))))
        if (mod(k-1,every).eq.0) then
          if (iexact.gt.0) then
            write(*,'(f6.2,2f18.10,es12.3)') xx(k),y1(k),
     &           exact(xx(k)),abs(y1(k)-exact(xx(k)))
          else
            write(*,'(f6.2,f18.10)') xx(k),y1(k)
          end if
        end if
      end do

c     ---- 驗算: 步長減半 (h, h/2, h/4)，在 h 的格點上比較 ----
c     RK4 為四階方法，max|y_h - y_h/2| / max|y_h/2 - y_h/4| 約為 16
      call rkdumb(vstart,nord,x1,x2,2*nstep,my_derivs)
      do k=1,nstep+1
        y2(k)=y(1,2*k-1)
      end do
      call rkdumb(vstart,nord,x1,x2,4*nstep,my_derivs)
      do k=1,nstep+1
        y3(k)=y(1,4*k-3)
      end do
      d1=0.
      d2=0.
      do k=1,nstep+1
        d1=max(d1,abs(y1(k)-y2(k)))
        d2=max(d2,abs(y2(k)-y3(k)))
      end do
      write(*,*) '----- Check: step halving -----'
      write(*,'(a,es10.3)') '  max|y_h   - y_h/2| = ',d1
      write(*,'(a,es10.3)') '  max|y_h/2 - y_h/4| = ',d2
      write(*,'(a,f8.3,a,f6.2)') '  ratio = ',d1/d2,
     &     '   order p = log2(ratio) = ',log(d1/d2)/log(2.)
      write(*,'(a,es10.3)') '  estimated error of y_h = ',d1*16./15.
      if (iexact.gt.0) then
        write(*,'(a,es10.3)') ' ----- Check: max|RK4 - exact| = ',err
      end if
      end

c     使用者提供的 derivs: 把 n 階 ODE 化成一階聯立方程
c     v(1)=y, v(2)=y', ..., v(n)=y^(n-1)
      subroutine my_derivs(x,v,dv)
      implicit none
      integer nord,iexact
      real c(0:3),p(0:2),q,r,s,w,t
      common /odepar/ c,p,q,r,s,w,t,nord,iexact
      real x,v(*),dv(*)
      integer k
      do k=1,nord-1
        dv(k)=v(k+1)
      end do
      dv(nord)=p(0)+p(1)*x+p(2)*x*x+q*exp(r*x)+s*sin(w*x)+t*cos(w*x)
      do k=0,nord-1
        dv(nord)=dv(nord)-c(k)*v(k+1)
      end do
      end

c     範例題的解析解 (iexact = 0 表示沒有解析解)
      real function exact(x)
      implicit none
      integer nord,iexact
      real c(0:3),p(0:2),q,r,s,w,t
      common /odepar/ c,p,q,r,s,w,t,nord,iexact
      real x
      if (iexact.eq.1) then
        exact=3.*exp(-x)-exp(-2.*x)+exp(x)
      else if (iexact.eq.2) then
        exact=cos(2.*x)+sin(2.*x)+x*x
      else if (iexact.eq.3) then
        exact=cos(x)+sin(2.*x)+x*x
      else
        exact=0.
      end if
      end
