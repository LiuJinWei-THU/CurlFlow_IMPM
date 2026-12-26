program test_step
   use mac_grid
   use blue_noise, only: seed_disk
   use euler_step
   implicit none
   integer, parameter :: n=20
   real(dp), parameter :: tol=1.e-10_dp
   type(mac_field) :: g,from_rest
   type(drive) :: f
   type(step_info) :: info,repeat
   real(dp) :: x(2,128,2),x0(2,128,2),y(2,128,2),r,t,energy,max_div,max_cfl,spread
   integer :: i,j,step

   call init_drive(f,0._dp,0.1_dp,0.3_dp,446)
   energy=0
   do i=0,n-1
      do j=0,n-1
         energy=energy+sum(force_at(f,real([i,j],dp)/n,0.47_dp)**2)
      end do
   end do
   if (abs(sqrt(energy/n**2)-0.3_dp)>tol) error stop 'Fourier RMS'
   call init_drive(f,1._dp,0.1_dp,0._dp,446)
   if (maxval(abs(force_at(f,[0.5_dp,0.5_dp],0._dp)-[0,1]))>tol) error stop 'Centre force'

   call seed_disk(x0(:,:,1),1701,r)
   x0(:,:,2)=x0(:,:,1)
   call init_grid(g,n,1._dp/n)
   from_rest=g
   x=x0
   call init_drive(f,0._dp,0.1_dp,0._dp,446)
   call advance(g,x,f,0._dp,0.02_dp,0.5_dp,tol,info)
   if (maxval(abs(x-x0))>0 .or. info%iterations/=0) error stop 'Rest state drift'

   ! An oversized initial trial must be rejected and leave no history.
   call init_drive(f,1._dp,0.1_dp,0.3_dp,446)
   call advance(g,x,f,0._dp,0.25_dp,0.5_dp,tol,info)
   if (info%cfl_retries==0 .or. info%cfl>0.5_dp+tol) error stop 'CFL retry'
   y=x0
   call advance(from_rest,y,f,0._dp,info%dt,0.5_dp,tol,repeat)
   if (maxval(abs(x-y))>tol .or. maxval(abs(g%u-from_rest%u))>tol .or. &
       maxval(abs(g%v-from_rest%v))>tol) error stop 'Rejected trial leaked into solution'
   print '(a,i0,a,es12.4)', 'CFL retries: ',info%cfl_retries,'  accepted dt = ',info%dt
   t=info%dt
   max_div=0
   max_cfl=0
   do step=1,48
      call advance(g,x,f,t,1._dp/48,0.5_dp,tol,info)
      t=t+info%dt
      max_div=max(max_div,info%div_after)
      max_cfl=max(max_cfl,info%cfl)
   end do
   spread=maxval(abs(x(:,:,1)-x(:,:,2)))
   print '(a,3es12.4)', 'Max divergence, CFL, paired coordinate difference: ',max_div,max_cfl,spread
   if (max_div>tol .or. max_cfl>0.5_dp+tol .or. spread<1.e-5_dp) error stop 'Dynamics'
   if (minval(x)<0 .or. maxval(x)>1) error stop 'Tracer outside box'
end program
