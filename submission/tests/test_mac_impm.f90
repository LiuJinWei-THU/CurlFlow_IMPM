program test_mac_impm
   use mac_grid, only: dp
   use disk_grid, only: disk_field
   use disk_direct, only: direct_samples,prepare_direct
   use disk_curl, only: disk_stream,recover_disk
   use tunnel_flow, only: init_tunnel
   use impm_transfer, only: stencil,make_stencil,scatter,gather,stress_force
   use impm_transport, only: wall_error,transport_velocity
   implicit none
   type(stencil) :: s,t
   type(disk_field) :: g
   type(direct_samples) :: direct
   type(disk_stream) :: psi
   real(dp), parameter :: h=0.05_dp,eps=1.e-11_dp
   real(dp) :: mx(0:6,0:5),fx(0:6,0:5),u(0:6,0:5),w(0:5,0:6),fz(0:5,0:6)
   real(dp) :: diss,q(2),normal_error(4),p(2),v(2),vp(2),vm(2),div
   character(*), parameter :: labels='ABCD'
   integer :: i,j,k

   ! Quadratic basis and derivative at r=0, then clipped-boundary partition.
   call make_stencil([2._dp,3._dp],h,6,5,s)
   if (maxval(abs(s%x-[.125_dp,.75_dp,.125_dp]))>eps) error stop 'Quadratic weights'
   if (maxval(abs(s%dx*h-[-.5_dp,0._dp,.5_dp]))>eps) error stop 'Quadratic derivatives'
   call make_stencil([0.01_dp,-0.45_dp],h,6,5,s)
   mx=0
   fx=0
   call scatter(s,2._dp,3._dp,mx,fx)
   if (abs(sum(mx)-2)+abs(sum(fx)-6)>eps) error stop 'Clipped P2G'
   u=7
   if (abs(gather(s,u)-7)>eps) error stop 'Constant G2P'

   ! u=2x+3z, w=-x-2z. D:D=10, so dissipation=20*mu*V.
   q=[2.75_dp,3.05_dp]
   call make_stencil(q-[0._dp,.5_dp],h,6,5,s)
   call make_stencil(q-[.5_dp,0._dp],h,5,6,t)
   do i=0,6
      do j=0,5
         u(i,j)=(2*i+3*(j+.5_dp))*h
         w(j,i)=(-(j+.5_dp)-2*i)*h
      end do
   end do
   if (abs(gather(s,u)-(2*q(1)+3*q(2))*h)>eps) error stop 'Affine u'
   if (abs(gather(t,w)+(q(1)+2*q(2))*h)>eps) error stop 'Affine w'
   fx=0
   fz=0
   call stress_force(s,t,u,w,0.1_dp,0.4_dp,fx,fz,diss)
   if (abs(diss-0.8_dp)>eps) error stop 'Particle dissipation'
   if (abs(sum(fx))+abs(sum(fz))>eps) error stop 'Force balance'
   if (abs(sum(u*fx)+sum(w*fz)+diss)>eps) error stop 'Virtual power identity'

   call init_tunnel(g,60,20,h,[0.63_dp,0.42_dp],0.30_dp,1._dp,eps)
   call prepare_direct(g,direct)
   call recover_disk(g,psi)
   do i=1,4
      normal_error(i)=wall_error(g,direct,psi,labels(i:i))
   end do
   if (minval(normal_error([1,2,4]))<0.01_dp.or.normal_error(3)>eps) error stop 'A/B/C/D wall trace'
   do i=0,1
      v=transport_velocity(g,direct,psi,'D',[real(i*3,dp),0.42_dp])
      if (abs(v(1)-g%speed)>eps) error stop 'D prescribed open end'
      v=transport_velocity(g,direct,psi,'D',[0.43_dp,real(i,dp)])
      if (abs(v(2))>eps) error stop 'D horizontal free-slip wall'
   end do
   p=[0.569_dp,0.781_dp]
   v=transport_velocity(g,direct,psi,'B',p)-transport_velocity(g,direct,psi,'C',p)
   if (norm2(v)>eps) error stop 'Ramping changed far field'
   do i=2,3
      p=[0.521_dp,0.718_dp]
      div=0
      do k=1,2
         q=0
         q(k)=1.e-6_dp
         vp=transport_velocity(g,direct,psi,labels(i:i),p+q)
         vm=transport_velocity(g,direct,psi,labels(i:i),p-q)
         div=div+(vp(k)-vm(k))/(2*q(k))
      end do
      if (abs(div)>1.e-5_dp) error stop 'Off-knot divergence'
   end do

   ! Check both staggered offsets and the second moment of the quadratic
   ! kernel. Interpolating a square returns x**2+h**2/4 at every phase.
   do j=0,g%ny-1
      do i=0,g%nx
         direct%u(i,j)=h**2*(real(i,dp)**2+2*(j+0.5_dp)**2)
      end do
   end do
   do j=0,g%ny
      do i=0,g%nx-1
         direct%v(i,j)=h**2*(3*(i+0.5_dp)**2+real(j,dp)**2)
      end do
   end do
   p=[1.317_dp,0.592_dp]
   v=transport_velocity(g,direct,psi,'D',p)
   q=[p(1)**2+2*p(2)**2+0.75_dp*h*h,3*p(1)**2+p(2)**2+h*h]
   if (norm2(v-q)>eps) error stop 'D direct quadratic velocity'
   if (norm2(v-transport_velocity(g,direct,psi,'A',p))<1.e-6_dp) error stop 'Duplicated bilinear path'
end program
