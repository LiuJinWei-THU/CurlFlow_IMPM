module impm_transport
   use mac_grid, only: dp
   use disk_grid, only: disk_field,closest_wall,in_obstacle
   use disk_direct, only: direct_samples,sample_direct
   use disk_curl, only: disk_stream,sample_curl,spline_value
   use disk_trace, only: first_contact
   use impm_transfer, only: quadratic_velocity
   implicit none
   private
   public :: transport_velocity,move,wall_error
contains
   pure function transport_velocity(g,f,s,method,x) result(v)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(in) :: f
      type(disk_stream), intent(in) :: s
      character, intent(in) :: method
      real(dp), intent(in) :: x(2)
      real(dp) :: v(2),p(2),val,grad(2)
      p=min(g%h*[g%nx,g%ny],max(0._dp,x))
      select case(method)
      case('A')
         v=sample_direct(g,f,p)
      case('B')
         call spline_value(s%nodes,p,val,grad)
         v=[grad(2),-grad(1)]
      case('C')
         call sample_curl(g,s,p,v)
      case('D')
         v=quadratic_velocity(g,f,p)
      case default
         error stop 'Unknown RK3 method'
      end select
   end function

   pure subroutine move(g,f,s,method,hold,x,velocity,dt,hit)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(in) :: f
      type(disk_stream), intent(in) :: s
      character, intent(in) :: method
      logical, intent(in) :: hold
      real(dp), intent(inout) :: x(2),velocity(2)
      real(dp), intent(in) :: dt
      logical, intent(out) :: hit
      real(dp) :: k1(2),k2(2),k3(2),y(2),a,cp(2),n(2),jac(2,2),dist,dx(2)
      k1=transport_velocity(g,f,s,method,x)
      k2=transport_velocity(g,f,s,method,x+dt*0.5_dp*k1)
      k3=transport_velocity(g,f,s,method,x+dt*0.75_dp*k2)
      y=x+dt*(2*k1+3*k2+4*k3)/9
      call first_contact(g,x,y,hit,a)
      if (hit) then
         x=x+a*(y-x)
         if (hold) then
            velocity=0
            return
         end if
         ! Optional active-contact control. Slide the remaining displacement
         ! in the local tangent plane and remove only inward carried momentum.
         call closest_wall(g,x,cp,n,jac,dist)
         dx=y-cp
         x=cp+1.e-8_dp*g%h*n
         y=x+dx-dot_product(dx,n)*n
         velocity=velocity-min(0._dp,dot_product(velocity,n))*n
         if (in_obstacle(g,y)) y=x
      end if
      x=y
   end subroutine

   ! Length-weighted RMS on the discrete wall, not on the analytic circle.
   ! Four interior midpoint samples per segment avoid nonunique vertex normals.
   pure function wall_error(g,f,s,method) result(rms)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(in) :: f
      type(disk_stream), intent(in) :: s
      character, intent(in) :: method
      real(dp) :: rms,l,total,edge(2),n(2),x(2),v(2)
      integer :: i,j
      total=0
      rms=0
      do i=1,g%nseg
         edge=g%p2(:,i)-g%p1(:,i)
         l=norm2(edge)
         n=[edge(2),-edge(1)]/l
         do j=1,4
            x=g%p1(:,i)+edge*((j-0.5_dp)/4)
            v=transport_velocity(g,f,s,method,x)
            rms=rms+l*dot_product(n,v)**2
            total=total+l
         end do
      end do
      rms=sqrt(rms/total)
   end function
end module
