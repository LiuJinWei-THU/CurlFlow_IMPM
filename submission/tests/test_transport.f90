program test_transport
   use mac_grid
   use field_sampling
   use transport
   implicit none
   type(mac_field) :: g,new
   type(stream_grid) :: s
   integer, parameter :: n=20
   integer :: j,m,k
   real(dp) :: x(2),y(2),dt,xx(2,1,2),yy(2,1,2),err(2),face,wall,expected
   logical :: ok

   ! Solid rotation in the interior is exact under staggered bilinear sampling.
   call init_grid(g,n,1._dp/n)
   call init_grid(new,n,g%h)
   do j=0,n-1
      g%u(:,j)=0.5_dp-(j+0.5_dp)*g%h
      g%v(j,:)=(j+0.5_dp)*g%h-0.5_dp
   end do
   call set_walls(g)
   do m=1,2
      dt=1._dp/(4*2**m)
      x=[0.65_dp,0.5_dp]
      do k=1,4*2**m
         call trace_rk3(g,x,dt,y,ok)
         if (.not.ok) error stop 'Rotation trace'
         x=y
      end do
      err(m)=norm2(x-0.5_dp-0.15_dp*[cos(1._dp),sin(1._dp)])
   end do
   print '(a,2es13.4,a,f8.4)', 'Frozen rotation errors: ',err,'  ratio ',err(1)/err(2)
   if (abs(err(1)/err(2)-8)>0.1_dp .or. err(1)>1.3e-5_dp) error stop 'RK3 convergence'

   ! The departure point uses the opposite time direction for both lattices.
   dt=0.01_dp
   call advect_velocity(g,dt,new,ok)
   if (.not.ok) error stop 'Grid trace'
   expected=0.1_dp*sin(dt)-0.025_dp*cos(dt)
   if (abs(new%u(12,10)-expected)>2.e-11_dp) error stop 'u backtrace'
   expected=0.025_dp*cos(dt)+0.1_dp*sin(dt)
   if (abs(new%v(10,12)-expected)>2.e-11_dp) error stop 'v backtrace'

   ! Check the two distinct *forward* samplers via the short-time limit.
   call init_grid(g,2,1._dp)
   g%u(1,0:1)=[1,-1]
   g%v(0:1,1)=[-1,1]
   call set_walls(g)
   call recover_stream(g,s,face,wall)
   xx(:,1,1)=[0.75_dp,0.25_dp]
   xx(:,1,2)=xx(:,1,1)
   dt=1.e-7_dp
   call move_pair(g,s,xx,dt,yy,ok)
   if (.not.ok) error stop 'Particle trace'
   if (maxval(abs((yy(1,1,:)-xx(1,1,:))/dt-[0.75_dp,0.6875_dp]))>1.e-6_dp) error stop 'Paired samples'
   call move_pair(g,s,xx,10._dp,yy,ok)
   if (ok) error stop 'Must reject a stage leaving the box'
end program
