program test_sampling
   use mac_grid
   use field_sampling
   implicit none
   type(mac_field) :: g
   type(stream_grid) :: s
   integer, parameter :: n=20
   real(dp), parameter :: pi=acos(-1._dp),tol=1.e-11_dp
   real(dp) :: p(0:n,0:n),w(-1:1),dw(-1:1),vel(2),q(2),x,y,ex(2),ey(2),eps
   real(dp) :: face,wall,normal,d_curl,d_linear,r
   integer :: i,j

   do i=-50,50
      r=i/100._dp
      call quadratic(r,w,dw)
      if (abs(sum(w)-1)>tol .or. abs(sum(dw))>tol) error stop 'Partition of unity'
      if (abs(w(1)-w(-1)-r)>tol .or. abs(dw(1)-dw(-1)-1)>tol) error stop 'Affine precision'
   end do

   ! Four-cell vortex: only psi(1,1)=1 inside. All diagonal ghosts must be +1.
   call init_grid(g,2,1._dp)
   g%u(1,0:1)=[1,-1]
   g%v(0:1,1)=[-1,1]
   call set_walls(g)
   call recover_stream(g,s,face,wall)
   if (maxval(abs(s%psi(-1:3:4,-1:3:4)-1))>tol) error stop 'Corner reflection'
   q=[0.75_dp,0.25_dp]
   vel=curl_flow(s,q)
   print '(a,2f10.6)', 'Curl at (0.75,0.25) = ',vel
   if (maxval(abs(vel-[0.6875_dp,-0.125_dp]))>tol) error stop 'Near-wall curl'
   vel=bilinear(g,q)
   if (maxval(abs(vel-[0.75_dp,-0.125_dp]))>tol) error stop 'Staggered offset'
   vel=curl_flow(s,[0.75_dp,0._dp])
   if (maxval(abs(vel-[0.6875_dp,0._dp]))>tol) error stop 'Slip at bottom'

   ! Known stream function scaled to a unit square; also checks the 1/h factor.
   call init_grid(g,n,1._dp/n)
   do j=0,n
      do i=0,n
         p(i,j)=sin(pi*i/n)*sin(2*pi*j/n)/pi
      end do
   end do
   g%u(:,0:n-1)=(p(:,1:n)-p(:,0:n-1))/g%h
   g%v(0:n-1,:)=-(p(1:n,:)-p(0:n-1,:))/g%h
   call set_walls(g)
   call recover_stream(g,s,face,wall)
   if (maxval(abs(s%psi(0:n,0:n)-p))>tol) error stop 'Recovery'
   vel=curl_flow(s,[0.5_dp,0._dp])
   if (abs(vel(1)-sin(2*pi/n)/pi/g%h*(0.75_dp+0.25_dp*cos(pi/n)))>tol) error stop 'h scaling'
   normal=0
   do i=0,400
      x=i/400._dp
      do j=0,1
         y=real(j,dp)
         vel=curl_flow(s,[x,y])
         normal=max(normal,abs(vel(2)))
         vel=curl_flow(s,[y,x])
         normal=max(normal,abs(vel(1)))
         vel=bilinear(g,[x,y])
         normal=max(normal,abs(vel(2)))
         vel=bilinear(g,[y,x])
         normal=max(normal,abs(vel(1)))
      end do
   end do
   if (normal>tol) error stop 'Normal flow at walls'

   ! Independent centred differences away from piece boundaries.
   eps=1.e-4_dp*g%h
   ex=[eps,0._dp]
   ey=[0._dp,eps]
   d_curl=0
   d_linear=0
   do j=0,n-1
      do i=0,n-1
         q=g%h*[i+0.31_dp,j+0.76_dp]
         d_curl=max(d_curl,abs(fd_div(curl_flow(s,q+ex),curl_flow(s,q-ex),curl_flow(s,q+ey),curl_flow(s,q-ey))))
         d_linear=max(d_linear,abs(fd_div(bilinear(g,q+ex),bilinear(g,q-ex),bilinear(g,q+ey),bilinear(g,q-ey))))
      end do
   end do
   print '(a,4es12.3)', 'max face error, wall speed, FD div (bilinear / curl): ',face,normal,d_linear,d_curl
   if (d_curl>1.e-8_dp .or. d_linear<0.01_dp) error stop 'Pointwise divergence comparison'
contains
   real(dp) function fd_div(xp,xm,yp,ym)
      real(dp), intent(in) :: xp(2),xm(2),yp(2),ym(2)
      fd_div=(xp(1)-xm(1)+yp(2)-ym(2))/(2*eps)
   end function
end program
