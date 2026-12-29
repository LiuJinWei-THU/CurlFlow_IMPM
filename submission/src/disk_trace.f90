! Shared frozen-field RK3 and continuous contact tests on each trial chord.
module disk_trace
   use mac_grid, only: dp
   use disk_grid, only: disk_field,closest_wall
   use disk_curl, only: disk_stream,sample_curl
   use disk_direct, only: direct_samples,sample_direct
   implicit none
   private
   public :: next_point,first_contact,ongoing,halted,pushed,exited,timed_out
   integer, parameter :: ongoing=0,halted=1,pushed=2,exited=3,timed_out=4
contains
   pure subroutine first_contact(g,x,y,hit,fraction)
      type(disk_field), intent(in) :: g
      real(dp), intent(in) :: x(2),y(2)
      logical, intent(out) :: hit
      real(dp), intent(out) :: fraction
      real(dp) :: edge(2),a,tol
      integer :: k,i,j,lo(2),hi(2)
      hit=.false.
      fraction=1
      tol=64*epsilon(g%h)*g%h*max(g%nx,g%ny)
      if (g%jagged) then
         ! Visit all cut cells in the chord's box, including ties on grid
         ! lines. A long chord may cross several teeth and end in fluid.
         lo=max(0,floor((min(x,y)-tol)/g%h))
         hi=min([g%nx-1,g%ny-1],floor((max(x,y)+tol)/g%h))
         do j=lo(2),hi(2)
            do i=lo(1),hi(1)
               k=g%cut(i,j)
               if (k>0) call intersect(k,hit,fraction)
            end do
         end do
         return
      end if
      if (any(max(x,y)<g%center-g%radius).or.any(min(x,y)>g%center+g%radius)) return
      ! Every cut segment lies inside the analytic circle. Exclude a chord
      ! if even its closest point is outside (especially useful for Figure 19).
      edge=y-x
      a=max(0._dp,min(1._dp,dot_product(g%center-x,edge)/max(sum(edge**2),tiny(g%h))))
      if (sum((x+a*edge-g%center)**2)>(g%radius+64*epsilon(g%h)*g%h*max(g%nx,g%ny))**2) return
      do k=1,g%nseg
         call intersect(k,hit,fraction)
      end do
   contains
      pure subroutine intersect(k,hit,fraction)
         integer, intent(in) :: k
         logical, intent(inout) :: hit
         real(dp), intent(inout) :: fraction
         real(dp) :: edge(2),n(2),d0,d1,a,b
         edge=g%p2(:,k)-g%p1(:,k)
         n=[edge(2),-edge(1)]/norm2(edge)
         d0=dot_product(x-g%p1(:,k),n)
         d1=dot_product(y-g%p1(:,k),n)
         ! Ignore departure from a previous contact and tangential travel.
         if (d0< -tol.or.d1>tol) return
         if (d1>= -tol) then
            if (d0<=tol) return
            a=1
         else
            a=max(0._dp,d0/(d0-d1))
         end if
         if (a>fraction) return
         b=dot_product(x+a*(y-x)-g%p1(:,k),edge)/norm2(edge)
         if (b< -tol.or.b>norm2(edge)+tol) return
         hit=.true.
         fraction=a
      end subroutine
   end subroutine

   pure subroutine next_point(g,b,s,mode,x,dt,y,elapsed,event)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(in) :: b
      type(disk_stream), intent(in) :: s
      character(1), intent(in) :: mode
      real(dp), intent(in) :: x(2),dt
      real(dp), intent(out) :: y(2),elapsed
      integer, intent(out) :: event
      integer :: outlet
      real(dp) :: k1(2),k2(2),k3(2),trial(2),extent(2),a,cp(2),normal(2),jac(2,2),dist
      logical :: hit
      extent=g%h*[g%nx,g%ny]
      outlet=merge(1,2,g%horizontal)
      call velocity(x,k1)
      call velocity(x+dt*0.5_dp*k1,k2)
      call velocity(x+dt*0.75_dp*k2,k3)
      trial=x+dt*(2*k1+3*k2+4*k3)/9
      y=trial
      event=ongoing
      elapsed=dt
      call first_contact(g,x,trial,hit,a)
      if (hit) then
         if (mode=='b') then
            ! Project the proposed endpoint, not the first point of contact.
            call closest_wall(g,trial,cp,normal,jac,dist)
            y=cp
            event=pushed
         else
            y=x+a*(trial-x)
            elapsed=a*dt
            event=halted
         end if
      else if (trial(outlet)>=extent(outlet)) then
         a=(extent(outlet)-x(outlet))/(trial(outlet)-x(outlet))
         y=x+a*(trial-x)
         y(outlet)=extent(outlet)
         elapsed=a*dt
         event=exited
      end if
   contains
      pure subroutine velocity(pos,v)
         real(dp), intent(in) :: pos(2)
         real(dp), intent(out) :: v(2)
         real(dp) :: sample(2)
         ! Stage points at the outlet use the edge value until event location.
         sample=max(0._dp,min(pos,extent))
         if (mode=='c') then
            call sample_curl(g,s,sample,v)
         else
            v=sample_direct(g,b,sample)
         end if
      end subroutine
   end subroutine
end module
