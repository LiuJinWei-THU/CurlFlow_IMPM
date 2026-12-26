module transport
   use mac_grid, only: dp,mac_field,set_walls
   use field_sampling, only: stream_grid,bilinear,curl_flow
   implicit none
   private
   public :: trace_rk3,advect_velocity,move_pair
contains
   pure function sample(g,x,s) result(v)
      type(mac_field), intent(in) :: g
      real(dp), intent(in) :: x(2)
      type(stream_grid), intent(in), optional :: s
      real(dp) :: v(2)
      if (present(s)) then
         v=curl_flow(s,x)
      else
         v=bilinear(g,x)
      end if
   end function

   ! Never sample outside the box. Reject a step instead of clipping tracers.
   pure logical function inside(x,length)
      real(dp), intent(in) :: x(2),length
      inside=all(x>=0._dp .and. x<=length)
   end function

   ! Frozen velocity, Kutta order three with nodes 0, 1/2, 3/4.
   ! Negative dt traces grid characteristics back; positive dt moves tracers.
   pure subroutine trace_rk3(g,x,dt,y,ok,s)
      type(mac_field), intent(in) :: g
      real(dp), intent(in) :: x(2),dt
      real(dp), intent(out) :: y(2)
      logical, intent(out) :: ok
      type(stream_grid), intent(in), optional :: s
      real(dp) :: k1(2),k2(2),k3(2),length
      length=g%h*g%n
      ok=.false.
      if (.not.inside(x,length)) return
      k1=sample(g,x,s)
      y=x+0.5_dp*dt*k1
      if (.not.inside(y,length)) return
      k2=sample(g,y,s)
      y=x+0.75_dp*dt*k2
      if (.not.inside(y,length)) return
      k3=sample(g,y,s)
      y=x+(dt/9)*(2*k1+3*k2+4*k3)
      ok=inside(y,length)
   end subroutine

   ! Always use bilinear velocity during grid advection (Curl-Flow, Sec. 3).
   ! Both components define each path, but only one is stored at its destination.
   subroutine advect_velocity(old,dt,new,ok)
      type(mac_field), intent(in) :: old
      real(dp), intent(in) :: dt
      type(mac_field), intent(inout) :: new
      logical, intent(out) :: ok
      integer :: i,j
      real(dp) :: x(2),departure(2),v(2)
      do j=0,old%n-1
         do i=1,old%n-1
            x=old%h*[real(i,dp),j+0.5_dp]
            call trace_rk3(old,x,-dt,departure,ok)
            if (.not.ok) return
            v=bilinear(old,departure)
            new%u(i,j)=v(1)
         end do
      end do
      do j=1,old%n-1
         do i=0,old%n-1
            x=old%h*[i+0.5_dp,real(j,dp)]
            call trace_rk3(old,x,-dt,departure,ok)
            if (.not.ok) return
            v=bilinear(old,departure)
            new%v(i,j)=v(2)
         end do
      end do
      call set_walls(new)
   end subroutine

   ! Shape (xy, particle, group). Do not modify x during a trial step.
   subroutine move_pair(g,s,x,dt,y,ok)
      type(mac_field), intent(in) :: g
      type(stream_grid), intent(in) :: s
      real(dp), intent(in) :: x(:,:,:),dt
      real(dp), intent(out) :: y(:,:,:)
      logical, intent(out) :: ok
      integer :: k
      do k=1,size(x,2)
         call trace_rk3(g,x(:,k,1),dt,y(:,k,1),ok)
         if (.not.ok) return
         call trace_rk3(g,x(:,k,2),dt,y(:,k,2),ok,s)
         if (.not.ok) return
      end do
   end subroutine
end module
