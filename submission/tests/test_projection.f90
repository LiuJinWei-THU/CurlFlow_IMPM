program test_projection
   use mac_grid
   implicit none
   type(mac_field) :: g
   integer, parameter :: n=20
   real(dp), parameter :: tol=1.e-11_dp,dt=1._dp/24
   real(dp) :: p2(0:1,0:1),p(0:n-1,0:n-1),div0(0:n-1,0:n-1),ap(0:n-1,0:n-1)
   real(dp) :: before,after,err,norm0
   integer :: i,j,it

   ! Two identical rows, reducing to the hand-worked two-cell example.
   call init_grid(g,2,0.05_dp)
   call project(g,dt,tol,p2,it,before,after)
   if (it/=0 .or. after>0) error stop 'Zero flow needs no iterations'
   g%u(1,:)=0.12_dp
   call project(g,dt,tol,p2,it,before,after)
   print '(a,2f10.6,a,es10.3)', 'Two-cell p = ',p2(:,0),'  max div = ',after
   if (maxval(abs(p2(0,:)+0.072_dp))>tol .or. maxval(abs(p2(1,:)-0.072_dp))>tol) error stop 'Pressure sign'
   if (maxval(abs(g%u))>tol .or. maxval(abs(g%v))>tol) error stop 'Shared face correction'

   call init_grid(g,n,1._dp/n)
   p=1
   call pressure_matrix(p,ap)
   if (maxval(abs(ap))>tol) error stop 'Pressure offset changed gradient'
   p=0
   p(0,0)=1
   p(0,5)=1
   p(6,6)=1
   call pressure_matrix(p,ap)
   if (maxval(abs([ap(0,0)-2,ap(0,5)-3,ap(6,6)-4]))>tol) error stop 'Neumann diagonal'
   do j=0,n-1
      do i=0,n-1
         g%u(i,j)=sin(0.27_dp*i+0.13_dp*j)
         g%v(i,j)=cos(0.21_dp*i-0.35_dp*j)
      end do
   end do
   call set_walls(g)
   call divergence(g,div0)
   norm0=sum(g%u(:,0:n-1)**2)+sum(g%v(0:n-1,:)**2)
   call project(g,dt,tol,p,it,before,after)
   call pressure_matrix(p,ap)
   err=maxval(abs(div0+dt*ap/g%h**2))
   if (err>tol .or. abs(sum(p)/size(p))>tol) error stop 'Poisson equation or mean'
   if (sum(g%u(:,0:n-1)**2)+sum(g%v(0:n-1,:)**2)>norm0+tol) error stop 'Projection added energy'
   if (before<1 .or. it==0 .or. after>tol) error stop 'Projection residual'
   print '(a,i0,a,3es13.4)', '20x20 CG steps = ',it,'  div before/after, scaled residual = ',before,after,err
   call project(g,dt,tol,p,it,before,after)
   if (maxval(abs(p))>tol) error stop 'Second projection changed solution'
end program
