! FLIP for Figure 19. Both runs transfer the same bilinear MAC weights.
! The choice of trajectory interpolant is made only by the RK3 tracer.
module flip_transfer
   use iso_fortran_env, only: int64
   use ieee_arithmetic, only: ieee_is_finite
   use mac_grid, only: dp
   use blue_noise, only: uniform
   use disk_grid, only: disk_field
   use disk_direct, only: direct_samples,prepare_direct,sample_direct
   use disk_trace, only: ongoing
   use tunnel_flow, only: advect_tunnel,project_tunnel
   implicit none
   private
   public :: seed_flip,step_flip,scatter_component,flip_stats,ppc
   integer, parameter :: ppc=8
   type :: flip_stats
      integer :: empty_cells=0,fallback_faces=0,contributors=0
      real(dp) :: peak_speed=0,mean_energy=0
   end type
contains
   ! Exactly eight jittered strata per grid cell. Extend the grid to the
   ! left by whole columns and discard any arrivals beyond the last frame.
   subroutine seed_flip(g,travel,seed,points)
      type(disk_field), intent(in) :: g
      real(dp), intent(in) :: travel
      integer, intent(in) :: seed
      real(dp), allocatable, intent(out) :: points(:,:)
      integer(int64) :: state
      integer :: i,j,k,cols,n,dx,dy
      real(dp) :: u,v
      if (seed<1.or.seed>=2147483647) error stop 'Invalid FLIP seed'
      state=seed
      cols=ceiling(travel/g%h)
      allocate(points(2,ppc*g%ny*(g%nx+cols)))
      n=0
      do i=g%nx-1,-cols,-1
         do j=0,g%ny-1
            dx=merge(4,2,uniform(state)<0.5_dp)
            dy=ppc/dx
            do k=0,ppc-1
               u=(mod(k,dx)+uniform(state))/dx
               v=(k/dx+uniform(state))/dy
               n=n+1
               points(:,n)=g%h*[i+u,j+v]
            end do
         end do
      end do
   end subroutine

   ! Scatter one component to its own staggered lattice. Clip weights at
   ! the outer domain consistently with constant tangential extension.
   pure subroutine scatter_component(q,v,momentum,mass)
      real(dp), intent(in) :: q(2),v
      real(dp), intent(inout) :: momentum(0:,0:),mass(0:,0:)
      real(dp) :: p(2),a,b,w(0:1,0:1)
      integer :: i,j
      p=max(0._dp,min(q,real(ubound(mass),dp)))
      i=min(floor(p(1)),ubound(mass,1)-1)
      j=min(floor(p(2)),ubound(mass,2)-1)
      a=p(1)-i
      b=p(2)-j
      w(:,0)=(1-b)*[1-a,a]
      w(:,1)=b*[1-a,a]
      mass(i:i+1,j:j+1)=mass(i:i+1,j:j+1)+w
      momentum(i:i+1,j:j+1)=momentum(i:i+1,j:j+1)+w*v
   end subroutine

   subroutine step_flip(g,old,dt,tol,time,born,status,pos,velocity,stats)
      type(disk_field), intent(inout) :: g
      type(direct_samples), intent(in) :: old
      real(dp), intent(in) :: dt,tol,time,born(:),pos(:,:)
      integer, intent(in) :: status(:)
      real(dp), intent(inout) :: velocity(:,:)
      type(flip_stats), intent(out) :: stats
      real(dp), allocatable :: mu(:,:),mv(:,:)
      logical, allocatable :: empty(:,:),missing_u(:,:),missing_v(:,:)
      type(direct_samples) :: before,delta
      integer :: i,j,k,nx,ny
      real(dp) :: q(2),speed2
      nx=g%nx
      ny=g%ny
      allocate(mu(0:nx,0:ny-1),mv(0:nx-1,0:ny),empty(0:nx-1,0:ny-1))
      allocate(missing_u(0:nx,0:ny-1),missing_v(0:nx-1,0:ny))
      mu=0
      mv=0
      g%u=0
      g%v=0
      empty=g%au(:nx-1,:)+g%au(1:,:)+g%av(:,:ny-1)+g%av(:,1:)>0
      do k=1,size(born)
         if (born(k)>time.or.status(k)/=ongoing) cycle
         q=pos(:,k)/g%h
         i=max(0,min(nx-1,int(q(1))))
         j=max(0,min(ny-1,int(q(2))))
         empty(i,j)=.false.
         call scatter_component(q-[0._dp,0.5_dp],velocity(1,k),g%u,mu)
         call scatter_component(q-[0.5_dp,0._dp],velocity(2,k),g%v,mv)
         stats%contributors=stats%contributors+1
      end do
      stats%empty_cells=count(empty)
      where (mu>epsilon(g%h)) g%u=g%u/mu
      where (mv>epsilon(g%h)) g%v=g%v/mv
      where (g%au<=0) g%u=0
      where (g%av<=0) g%v=0
      ! A face belongs to two cells. If either is empty, or if a face
      ! received no weight, backtrace that face in the previous field.
      missing_u=.false.
      missing_v=.false.
      missing_u(1:nx-1,:)=(empty(:nx-2,:).or.empty(1:,:).or.mu(1:nx-1,:)<=epsilon(g%h)).and.g%au(1:nx-1,:)>0
      missing_v(:,1:ny-1)=(empty(:,:ny-2).or.empty(:,1:).or.mv(:,1:ny-1)<=epsilon(g%h)).and.g%av(:,1:ny-1)>0
      stats%fallback_faces=count(missing_u)+count(missing_v)
      if (stats%fallback_faces>0) call advect_tunnel(g,old,dt,missing_u,missing_v)
      ! Unsupported boundary faces already have prescribed values, so do
      ! not feed a spurious acceleration to an incoming particle there.
      where (mu(0,:)<=epsilon(g%h)) g%u(0,:)=g%speed
      where (mu(nx,:)<=epsilon(g%h)) g%u(nx,:)=g%speed
      call prepare_direct(g,before)
      call project_tunnel(g,tol)
      call prepare_direct(g,delta)
      delta%u=delta%u-before%u
      delta%v=delta%v-before%v
      ! Pure FLIP increment, with no PIC blending or position correction.
      do k=1,size(born)
         if (born(k)>time.or.status(k)/=ongoing) cycle
         velocity(:,k)=velocity(:,k)+sample_direct(g,delta,pos(:,k))
         speed2=sum(velocity(:,k)**2)
         if (.not.ieee_is_finite(speed2)) error stop 'Nonfinite FLIP velocity'
         stats%peak_speed=max(stats%peak_speed,speed2)
         stats%mean_energy=stats%mean_energy+speed2
      end do
      stats%peak_speed=sqrt(stats%peak_speed)
      stats%mean_energy=stats%mean_energy/(2*max(1,stats%contributors))
   end subroutine
end module
