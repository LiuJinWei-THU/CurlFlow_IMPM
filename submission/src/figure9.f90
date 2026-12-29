! Frozen MAC velocity, two direct-interpolation policies and Curl-Flow.
! Usage: figure9 existing_output_directory [settings.nml]
program figure9
   use mac_grid, only: dp
   use disk_grid, only: disk_field,make_disk
   use disk_direct, only: direct_samples,prepare_direct
   use disk_curl, only: disk_stream,recover_disk,sample_curl
   use disk_trace
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   type(disk_field) :: g
   type(direct_samples) :: b
   type(disk_stream) :: s
   integer :: nx=15,ny=30,nseed=50
   real(dp) :: radius=0.3_dp,speed=1._dp,seed_y_h=0.3_dp,dt_h=0.02_dp,mark_h=1.5_dp,div_tol=1.e-11_dp
   namelist /disk_experiment/ nx,ny,radius,speed,nseed,seed_y_h,dt_h,mark_h,div_tol
   character(1024) :: folder,config
   integer :: unit,ierr,paths,stats,k,max_steps
   real(dp) :: h,center(2),height,dt,mark_dt,section
   if (command_argument_count()<1.or.command_argument_count()>2) &
      error stop 'Usage: figure9 existing_output_directory [settings.nml]'
   call get_command_argument(1,folder,status=ierr)
   if (ierr/=0.or.len_trim(folder)==0) error stop 'Invalid output directory'
   if (command_argument_count()==2) then
      call get_command_argument(2,config,status=ierr)
      if (ierr/=0) error stop 'Invalid config path'
      open(newunit=unit,file=trim(config),status='old',action='read')
      read(unit,nml=disk_experiment)
      close(unit)
   end if
   if (.not.all(ieee_is_finite([radius,speed,seed_y_h,dt_h,mark_h,div_tol]))) error stop 'Nonfinite input'
   if (min(nx,ny)<6.or.nseed<2.or.min(speed,mark_h,div_tol,dt_h)<=0.or.dt_h>0.1_dp) error stop 'Bad sizes or step'
   h=1._dp/nx
   height=ny*h
   center=[0.5_dp,height/2]
   section=0.9_dp*height
   if (radius<h.or.radius+1.5_dp*h>=minval(center)) error stop 'Disk too small or close to outer wall'
   if (seed_y_h<0.or.seed_y_h*h>=center(2)-radius.or.section<=center(2)+radius) error stop 'Bad seed or section'
   dt=dt_h*h/speed
   mark_dt=mark_h*h/speed
   if (4._dp*ny/dt_h>huge(1)-1) error stop 'Time step too small'
   max_steps=ceiling(4._dp*ny/dt_h)

   ! Freeze once. Neither tracer motion nor extension changes g.
   call make_disk(g,nx,ny,h,center,radius,speed,div_tol)
   call prepare_direct(g,b)
   call recover_disk(g,s)
   call output(unit,'settings.csv')
   write(unit,'(a)') 'nx,ny,h,cx,cy,radius,speed,nseed,dt,mark_dt'
   write(unit,'(*(g0,:,","))') nx,ny,h,center,radius,speed,nseed,dt,mark_dt
   close(unit)
   call output(unit,'settings.nml')
   write(unit,nml=disk_experiment)
   close(unit)
   call output(unit,'segments.csv')
   write(unit,'(a)') 'x1,y1,x2,y2'
   do k=1,g%nseg
      write(unit,'(*(g0,:,","))') g%p1(:,k),g%p2(:,k)
   end do
   close(unit)
   call output(unit,'projection.csv')
   write(unit,'(a)') 'iterations,div_before,div_after,face_error,psi_g,wall_spread'
   write(unit,'(*(g0,:,","))') g%iterations,g%div_before,g%div_after,s%face_error,s%wall,s%wall_spread
   close(unit)
   call output(paths,'trajectories.csv')
   write(paths,'(a)') 'group,id,step,t,x,y,event'
   call output(stats,'summary.csv')
   write(stats,'(a)') 'group,exits,halts,timeouts,hit_particles,contacts,section_y,crossings,gap_h,max_psi_drift'
   print '(a,i0,a,es12.4,a,f10.6)','Projection iterations ',g%iterations,', divergence ',g%div_after,', wall psi ',s%wall
   call run_group('a')
   call run_group('b')
   call run_group('c')
   close(paths)
   close(stats)
contains
   subroutine output(u,name)
      integer, intent(out) :: u
      character(*), intent(in) :: name
      open(newunit=u,file=trim(folder)//'/'//name,status='replace',action='write')
   end subroutine

   subroutine run_group(mode)
      character(1), intent(in) :: mode
      integer :: id,step,event,contacts,hits,passes,stops,late,crossings
      real(dp) :: x(2),y(2),elapsed,t,xcut,left,right,gap,psi0,psi,vel(2),drift
      logical :: touched,crossed
      contacts=0
      hits=0
      passes=0
      stops=0
      late=0
      crossings=0
      drift=0
      left=-1
      right=2
      do id=1,nseed
         x=[(id-0.5_dp)/nseed,seed_y_h*h]
         touched=.false.
         crossed=.false.
         write(paths,'(*(g0,:,","))') mode,id,0,0._dp,x,ongoing
         if (mode=='c') call sample_curl(g,s,x,vel,psi0)
         do step=1,max_steps
            call next_point(g,b,s,mode,x,dt,y,elapsed,event)
            if (.not.all(ieee_is_finite(y)).or.any(y<0).or.any(y>[1._dp,height])) error stop 'Invalid tracer'
            t=(step-1)*dt+elapsed
            if (event==halted.or.event==pushed) then
               contacts=contacts+1
               if (.not.touched) hits=hits+1
               touched=.true.
            end if
            if (.not.crossed.and.x(2)<section.and.y(2)>=section) then
               xcut=x(1)+(y(1)-x(1))*(section-x(2))/(y(2)-x(2))
               if (xcut<=center(1)) left=max(left,xcut)
               if (xcut>=center(1)) right=min(right,xcut)
               crossed=.true.
               crossings=crossings+1
            end if
            if (mode=='c') then
               call sample_curl(g,s,y,vel,psi)
               drift=max(drift,abs(psi-psi0))
            end if
            if (step==max_steps.and.(event==ongoing.or.event==pushed)) event=timed_out
            write(paths,'(*(g0,:,","))') mode,id,step,t,y,event
            select case(event)
            case(exited)
               passes=passes+1
               exit
            case(halted)
               stops=stops+1
               exit
            case(timed_out)
               late=late+1
               exit
            end select
            x=y
         end do
      end do
      ! -1 denotes no crossing pair, or an inapplicable streamline invariant.
      gap=merge((right-left)/h,-1._dp,left>=0.and.right<=1)
      if (mode/='c') drift=-1
      write(stats,'(*(g0,:,","))') mode,passes,stops,late,hits,contacts,section,crossings,gap,drift
      print '(a,a,i0,a,i0,a,i0,a,f9.5)',mode,' exits ',passes,', hit particles ',hits,', contacts ',contacts,', gap/h ',gap
   end subroutine
end program
