program test_disk_curl
   use mac_grid, only: dp
   use disk_grid, only: disk_field,make_disk
   use disk_curl
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   type(disk_field) :: g
   type(disk_stream) :: s
   ! Some samples coincide with C1 spline knots, where the centered
   ! difference of the rotated gradient converges only linearly.
   real(dp), parameter :: h=1._dp/15,eps=5.e-7_dp*h
   real(dp) :: edge(2),n(2),t(2),x(2),q(2),v(2),w(2),grad(2),base,val,a,b,fd(2)
   real(dp) :: raw,normal,slip,fd_err,div,div_err
   integer :: k,j,i
   call make_disk(g,15,30,h,[0.5_dp,1._dp],0.3_dp,1._dp,1.e-11_dp)
   call recover_disk(g,s)
   if (abs(s%wall+0.5_dp)>1.e-10_dp.or.s%wall_spread>1.e-10_dp) error stop 'Wrong disk constant'
   if (s%face_error>1.e-10_dp) error stop 'Open flux reconstruction'
   do i=0,1
      do j=0,49
         call sample_curl(g,s,[real(i,dp),2*(j+0.5_dp)/50],v,val)
         if (abs(val+i)>1.e-11_dp.or.abs(v(1))>1.e-11_dp) error stop 'Different left and right constants'
         call sample_curl(g,s,[(j+0.5_dp)/50,2._dp*i],v,val)
         if (abs(v(2)-1)>1.e-11_dp) error stop 'Prescribed flow through ends'
      end do
   end do
   raw=0
   normal=0
   slip=0
   fd_err=0
   div_err=0
   do k=1,g%nseg
      edge=g%p2(:,k)-g%p1(:,k)
      t=edge/norm2(edge)
      n=[t(2),-t(1)]
      do j=1,9
         x=g%p1(:,k)+edge*(0.1_dp*j)
         call spline_value(s%nodes,x,base,grad)
         call sample_curl(g,s,x,v,val)
         if (abs(val-s%wall)>1.e-12_dp) error stop 'Wall value mismatch'
         raw=max(raw,abs(dot_product(t,grad)))
         normal=max(normal,abs(dot_product(v,n)))
         slip=max(slip,abs(dot_product(t,v)+dot_product(n,grad)))
         ! Differentiate the *value* and velocity independently in the ramp band.
         x=x+0.37_dp*h*n
         call sample_curl(g,s,x,v,val)
         if (.not.all(ieee_is_finite([v,val]))) error stop 'Nonfinite near-wall sample'
         div=0
         do i=1,2
            q=0
            q(i)=eps
            call sample_curl(g,s,x+q,w,a)
            div=div+w(i)
            call sample_curl(g,s,x-q,w,b)
            div=div-w(i)
            fd(i)=(a-b)/(2*eps)
         end do
         fd_err=max(fd_err,norm2(fd-[-v(2),v(1)]))
         div_err=max(div_err,abs(div/(2*eps)))
      end do
   end do
   print '(a,5es14.5)','Raw and corrected normal, slip error, gradient error, div ',raw,normal,slip,fd_err,div_err
   if (raw<1.e-3_dp.or.max(normal,slip)>1.e-10_dp) error stop 'Wall correction'
   if (fd_err>1.e-7_dp.or.div_err>1.e-6_dp) error stop 'Chain rule or pointwise divergence'
end program
