program test_dam_curl
  use dam_curl
  use iso_fortran_env, only: dp=>real64
  implicit none
  type(stream_grid) :: g
  integer,parameter :: nx=24,nz=18
  real(dp) :: vel(2,0:nx,0:nz),phi(nx,nz),v(2),a(2),b(2),x,y,eps,d
  integer :: i,j
  logical :: wet(nx,nz)
  wet=.false.; wet(1:15,1:11)=.true.
  ! Exact linear extension of psi=x*z. Slip walls along x=0 and z=0.
  do j=0,nz
    do i=0,nx
      vel(:,i,j)=[real(i,dp),-real(j,dp)]
    end do
  end do
  call recover(g,vel,wet,.true.)
  if(g%fit_error>1.e-9_dp.or.g%nquad==0) error stop 'graph recovery'
  v=sample(g,6.11_dp,11.35_dp)
  if(maxval(abs(v-[6.11_dp,-11.35_dp]))>1.e-8_dp) error stop 'flat extension'
  v=sample(g,15.1_dp,10.99_dp)
  if(maxval(abs(v-[15.1_dp,-10.99_dp]))>1.e-8_dp) error stop 'corner extension'
  ! Two separated droplets with an arbitrary, large gauge difference.
  ! A uniform translation must remain uniform across the intervening gap.
  wet=.false.; wet(4:6,5:7)=.true.; wet(9:11,5:7)=.true.
  vel(1,:,:)=.7_dp; vel(2,:,:)=-.3_dp
  g%c(8:11,:)=g%c(8:11,:)+90
  call recover(g,vel,wet,.true.)
  v=sample(g,5.99_dp,5.25_dp)
  if(maxval(abs(v-[.7_dp,-.3_dp]))>1.e-8_dp) error stop 'detached gauge left'
  v=sample(g,8.1_dp,6.25_dp)
  if(maxval(abs(v-[.7_dp,-.3_dp]))>1.e-8_dp) error stop 'detached gauge right'
  ! Stream-function samples for -x*(1+.4*z) on a translated local stencil.
  do j=5,7
    do i=5,7
      g%c(i,j)=-(i-6)*(1+.4_dp*(j-6))
    end do
  end do
  v=sample(g,6._dp,6.25_dp)
  if(abs(v(2)-1.1_dp)>1.e-12_dp) error stop '9-point sample'
  ! Non-closed field with an inclined free surface and a detached droplet.
  do j=1,nz
    do i=1,nx
      phi(i,j)=j-5.24_dp-.3_dp*i
    end do
  end do
  phi(4,16)=-0.3_dp
  wet=phi<0
  do j=0,nz
    do i=0,nx
      vel(:,i,j)=[sin(.33_dp*i)*j/8,cos(.22_dp*j)*i/15]
    end do
  end do
  vel(1,0,:)=0;vel(1,nx,:)=0;vel(2,:,0)=0
  call recover(g,vel,wet,.true.)
  call fit_interface(g,vel,phi,.true.)
  if(g%normal_out>=g%normal_in.or.g%nseg<22) error stop 'interface fit'
  v=sample(g,3.5_dp,15.5_dp)
  eps=1.e-4_dp
  do i=1,200
    x=.012_dp+i*.118_dp; y=5.069_dp+.3_dp*x
    a=sample(g,x+eps,y); b=sample(g,x-eps,y)
    d=(a(1)-b(1))/(2*eps)
    a=sample(g,x,y+eps); b=sample(g,x,y-eps)
    d=d+(a(2)-b(2))/(2*eps)
    if(abs(d)>1.e-8_dp) error stop 'curl divergence'
    a=sample(g,x,0._dp)
    if(abs(a(2))>1.e-12_dp) error stop 'wall flux'
  end do
  print *, 'PASS dam graph, extrapolation, surface fit, walls and FD divergence'
end program
