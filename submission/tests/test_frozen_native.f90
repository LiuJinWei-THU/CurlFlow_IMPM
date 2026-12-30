! Offline acceptance test linked only against dam_curl.
! check_frozen_mass.py --native creates the test input in a scratch folder.
program test_frozen_native
  use iso_fortran_env, only: dp => real64
  use dam_curl, only: stream_grid, recover, extrapolate, sample, fit_interface
  implicit none
  integer :: nx, nz, n, k, pass, unit
  integer, allocatable :: active(:,:)
  real(dp) :: h, dt, s(2), a(2), b(2), u(2), vmax, xmax, cmax, limit(2)
  real(dp), allocatable :: vel(:,:,:), phi(:,:), x(:,:), c(:,:), vref(:,:), tref(:,:)
  type(stream_grid) :: g
  open(newunit=unit,file="fields.bin",form="unformatted",access="stream",status="old",action="read")
  read(unit) nx,nz,n,h,dt
  allocate(vel(2,0:nx,0:nz),phi(nx,nz),active(nx,nz),x(2,n),c(-1:nx+1,-1:nz+1),vref(2,n),tref(2,n))
  read(unit) vel,phi,active,x
  call recover(g,vel,active==1,.true.)
  limit=[nx,nz]*h-h*1.e-7_dp
  do pass=0,1
    read(unit) c,vref,tref
    if(pass==0) then
      cmax=maxval(abs(g%c-c),mask=g%level>=0)
      if(cmax>1.e-8_dp) error stop "Original wet fit mismatch"
    end if
    ! Regenerate air, re-select limiters and reflect the walls from wet data alone.
    where(g%level>0) g%level=-1
    g%level(-1,:)=-1; g%level(nx+1,:)=-1
    g%level(:,-1)=-1; g%level(:,nz+1)=-1
    g%c=merge(c,0._dp,g%level==0)
    call extrapolate(g,vel,.true.)
    cmax=maxval(abs(g%c-c),mask=g%level>=0)
    if(cmax>1.e-11_dp) error stop "Misaligned air stencil"
    call fit_interface(g,vel,phi,.false.)
    xmax=0; vmax=0
    do k=1,n
      s=x(:,k)
      u=sample(g,s(1)/h,s(2)/h)
      vmax=max(vmax,maxval(abs(u-vref(:,k))))
      a=min(limit,max(0._dp,s+dt*u))
      b=min(limit,max(0._dp,.75_dp*s+.25_dp*(a+dt*sample(g,a(1)/h,a(2)/h))))
      a=min(limit,max(0._dp,s/3+(2._dp/3)*(b+dt*sample(g,b(1)/h,b(2)/h))))
      xmax=max(xmax,maxval(abs(a-(s+dt*tref(:,k)))))
    end do
    if(vmax>1.e-11_dp.or.xmax>1.e-12_dp) error stop "Velocity or RK mismatch"
    write(*,'(4(i0,1x),4(es24.16,1x))') pass,g%nquad,g%nlinear,g%nseg,cmax,vmax,xmax,g%normal_in
  end do
  close(unit)
end program
