module euler_step
   use iso_fortran_env, only: int64
   use mac_grid, only: dp,mac_field,project
   use field_sampling, only: recover_stream,stream_grid
   use transport, only: advect_velocity,move_pair
   use blue_noise, only: uniform
   implicit none
   private
   public :: drive,init_drive,force_at,step_info,advance,default_waves,modes

   ! Reproducible choice of forcing, not the unpublished particle/force data.
   integer, parameter :: modes=8
   real(dp), parameter :: tau=2*acos(-1._dp)
   integer, parameter :: default_waves(2,modes)=reshape([1,0, 0,1, 1,1, 1,-2, 2,1, 2,-2, 3,1, 1,3],[2,modes])
   type :: drive
      real(dp) :: peak,sigma,phase(modes),omega(modes),vector(2,modes)
      integer :: wave(2,modes)
   end type

   type :: step_info
      real(dp) :: dt,cfl,div_before,div_after,face_error,wall_error
      integer :: iterations,cfl_retries,box_retries
   end type
contains
   subroutine init_drive(f,peak,sigma,rms,seed,waves)
      type(drive), intent(out) :: f
      real(dp), intent(in) :: peak,sigma,rms
      integer, intent(in) :: seed
      integer, intent(in), optional :: waves(2,modes)
      integer :: k,j
      integer(int64) :: state
      real(dp) :: perp(2)
      if (sigma<=0 .or. rms<0 .or. seed<1 .or. seed>=2147483647) error stop 'Invalid forcing'
      f%peak=peak
      f%sigma=sigma
      f%wave=default_waves
      if (present(waves)) f%wave=waves
      state=seed
      do k=1,modes
         if (all(f%wave(:,k)==0)) error stop 'Zero wave vector'
         do j=1,k-1
            if (all(f%wave(:,j)==f%wave(:,k)) .or. all(f%wave(:,j)==-f%wave(:,k))) &
               error stop 'Duplicate Fourier mode'
         end do
         f%phase(k)=tau*uniform(state)
         f%omega(k)=tau/(1+2*uniform(state))
         if (uniform(state)<0.5_dp) f%omega(k)=-f%omega(k)
         perp=[-f%wave(2,k),f%wave(1,k)]
         f%vector(:,k)=rms*sqrt(2._dp/modes)*perp/norm2(perp)
      end do
   end subroutine

   pure function force_at(f,x,t) result(a)
      type(drive), intent(in) :: f
      real(dp), intent(in) :: x(2),t
      real(dp) :: a(2),angle
      integer :: k
      a=[0._dp,f%peak*exp(-sum((x-0.5_dp)**2)/(2*f%sigma**2))]
      do k=1,modes
         angle=tau*(f%wave(1,k)*x(1)+f%wave(2,k)*x(2))+f%phase(k)+f%omega(k)*t
         a=a+f%vector(:,k)*cos(angle)
      end do
   end function

   subroutine add_force(g,f,t,dt)
      type(mac_field), intent(inout) :: g
      type(drive), intent(in) :: f
      real(dp), intent(in) :: t,dt
      integer :: i,j
      real(dp) :: a(2)
      do j=0,g%n-1
         do i=1,g%n-1
            a=force_at(f,g%h*[real(i,dp),j+0.5_dp],t)
            g%u(i,j)=g%u(i,j)+dt*a(1)
         end do
      end do
      do j=1,g%n-1
         do i=0,g%n-1
            a=force_at(f,g%h*[i+0.5_dp,real(j,dp)],t)
            g%v(i,j)=g%v(i,j)+dt*a(2)
         end do
      end do
   end subroutine

   real(dp) function speed_bound(g)
      type(mac_field), intent(in) :: g
      speed_bound=maxval(abs(g%u))+maxval(abs(g%v))
   end function

   ! One accepted substep. Rejected trials leave both the flow and the two
   ! particle clouds untouched, and the forcing only depends on physical time.
   subroutine advance(g,x,f,t,max_dt,cfl_limit,tol,info)
      type(mac_field), intent(inout) :: g
      real(dp), intent(inout) :: x(:,:,:)
      type(drive), intent(in) :: f
      real(dp), intent(in) :: t,max_dt,cfl_limit,tol
      type(step_info), intent(out) :: info
      type(mac_field) :: trial
      type(stream_grid) :: s
      real(dp), allocatable :: moved(:,:,:)
      real(dp) :: pressure(0:g%n-1,0:g%n-1),dt,old_bound
      integer :: attempt
      logical :: ok
      if (max_dt<=0 .or. cfl_limit<=0 .or. tol<=0) error stop 'Invalid step limits'
      if (size(x,1)/=2 .or. size(x,2)<1 .or. size(x,3)/=2) error stop 'Expected paired tracers'
      allocate(moved(2,size(x,2),2))
      trial=g
      old_bound=speed_bound(g)
      dt=max_dt
      if (old_bound*dt>cfl_limit*g%h) dt=cfl_limit*g%h/old_bound
      info%cfl_retries=0
      info%box_retries=0
      do attempt=1,24
         call advect_velocity(g,dt,trial,ok)
         if (ok) then
            call add_force(trial,f,t+dt/2,dt)
            call project(trial,dt,tol,pressure,info%iterations,info%div_before,info%div_after)
            info%cfl=dt*max(old_bound,speed_bound(trial))/g%h
            if (info%cfl>cfl_limit*(1+1.e-12_dp)) then
               info%cfl_retries=info%cfl_retries+1
               dt=dt*0.95_dp*cfl_limit/info%cfl
               cycle
            end if
            call recover_stream(trial,s,info%face_error,info%wall_error)
            call move_pair(trial,s,x,dt,moved,ok)
            if (ok) then
               info%dt=dt
               x=moved
               g=trial
               return
            end if
         end if
         info%box_retries=info%box_retries+1
         dt=dt/2
      end do
      error stop 'No admissible time step in 24 attempts'
   end subroutine
end module
