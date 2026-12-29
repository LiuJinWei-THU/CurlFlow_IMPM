program test_flip_transfer
   use mac_grid, only: dp
   use disk_grid, only: disk_field
   use disk_direct, only: direct_samples,prepare_direct
   use disk_trace, only: ongoing,halted,exited
   use tunnel_flow, only: init_tunnel,step_tunnel
   use flip_transfer, only: scatter_component,step_flip,flip_stats
   implicit none
   real(dp) :: mass(0:2,0:2),momentum(0:2,0:2),vel(2,5),initial(2,5),pos(2,5),born(5)
   real(dp), parameter :: dt=0.002_dp,tol=1.e-11_dp
   integer :: status(5)
   type(disk_field) :: a,b
   type(direct_samples) :: old
   type(flip_stats) :: stats

   mass=0
   momentum=0
   call scatter_component([1.25_dp,0.5_dp],3._dp,momentum,mass)
   if (abs(sum(mass)-1)>tol.or.abs(sum(momentum)-3)>tol) error stop 'P2G conservation'
   if (abs(mass(1,0)-0.375_dp)>tol.or.abs(mass(2,1)-0.125_dp)>tol) error stop 'P2G weights'

   call init_tunnel(a,60,20,0.05_dp,[0.63_dp,0.42_dp],0.3_dp,1._dp,tol,.true.)
   b=a
   call prepare_direct(a,old)
   pos(1,:)=0.4_dp
   pos(2,:)=0.7_dp
   status=[ongoing,ongoing,halted,exited,ongoing]
   born=[0._dp,0._dp,0._dp,0._dp,1._dp]
   initial=99
   initial(:,1)=[1._dp,-0.1_dp]
   initial(:,2)=[0.25_dp,0.3_dp]
   vel=initial
   call step_flip(a,old,dt,tol,0._dp,born,status,pos,vel,stats)
   if (stats%contributors/=2.or.stats%fallback_faces<1) error stop 'FLIP particle selection'
   if (any(vel(:,3:)/=initial(:,3:))) error stop 'Inactive particle received increment'
   if (maxval(abs(vel(:,1)-initial(:,1)))<1.e-9_dp) error stop 'Missing FLIP velocity increment'
   if (maxval(abs((vel(:,1)-vel(:,2))-(initial(:,1)-initial(:,2))))>tol) error stop 'Unexpected PIC blending'

   ! When no particles can contribute, every open interior face must use
   ! exactly the same backtrace and projection as the passive Euler step.
   a=b
   status=halted
   call step_flip(a,old,dt,tol,0._dp,born,status,pos,vel,stats)
   call step_tunnel(b,old,dt,tol)
   if (stats%contributors/=0.or.stats%empty_cells<=0) error stop 'Fallback counters'
   if (maxval(abs(a%u-b%u))>tol.or.maxval(abs(a%v-b%v))>tol) error stop 'Wrong semi-Lagrangian fallback'
end program
