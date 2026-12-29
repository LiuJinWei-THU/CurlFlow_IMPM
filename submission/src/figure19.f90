! Figure 19 (passive particles). H = 1, L = 3. One projected Euler flow per
! resolution, paired tracers with identical release times and collision policy.
program figure19
   use iso_fortran_env, only: real32
   use ieee_arithmetic, only: ieee_is_finite
   use mac_grid, only: dp
   use blue_noise, only: seed_disk
   use disk_grid, only: disk_field,init_geometry,in_obstacle
   use tunnel_flow, only: init_tunnel,step_tunnel
   use disk_direct, only: direct_samples,prepare_direct
   use disk_curl, only: disk_stream,recover_disk
   use disk_trace, only: next_point,ongoing,halted,exited
   implicit none
   integer :: ny=20,frames=361,density=22500,seed=190217,bins_y=60
   real(dp) :: cx=0.63_dp,cy=0.42_dp,radius=0.30_dp,speed=1._dp
   real(dp) :: frame_dt=0.025_dp,cfl=0.5_dp,div_tol=1.e-11_dp
   logical :: jagged=.false.
   namelist /tunnel_experiment/ ny,cx,cy,radius,speed,frames,frame_dt,cfl,div_tol,density,seed,bins_y,jagged
   character(1024) :: folder,config
   character, parameter :: method(2)=['a','c']  ! use the Figure 9 halt policy for both
   type(disk_field) :: g
   type(direct_samples) :: b
   type(disk_stream) :: s
   integer :: out,steps,stats,stream,ios,n,frame,step,group,k
   integer :: active(2),hits(2),escaped(2),wake_x
   integer, allocatable :: status(:,:)
   real(dp) :: h,t,dt,target,bound,change,empty(2)
   real(dp), allocatable :: pos(:,:,:),born(:)
   real(real32), allocatable :: buf(:,:)
   logical, allocatable :: filled(:,:)

   if (command_argument_count()<1.or.command_argument_count()>3) &
      error stop 'Usage: figure19 output_directory [settings.nml [ny]]'
   call get_command_argument(1,folder,status=ios)
   if (ios/=0.or.len_trim(folder)==0) error stop 'Missing or invalid directory'
   if (command_argument_count()>=2) then
      call get_command_argument(2,config,status=ios)
      if (ios/=0) error stop 'Invalid path'
      open(newunit=out,file=trim(config),status='old',action='read')
      read(out,nml=tunnel_experiment)
      close(out)
   end if
   if (command_argument_count()==3) then
      call get_command_argument(3,config,status=ios)
      if (ios/=0) error stop 'Invalid grid size'
      read(config,*) ny
   end if
   if (.not.all(ieee_is_finite([cx,cy,radius,speed,frame_dt,cfl,div_tol]))) error stop 'Nonfinite parameter'
   if (min(speed,frame_dt,cfl,div_tol,radius)<=0.or.cfl>1.or.frames<2) error stop 'Invalid time or solver parameters'
   if (ny<8.or.ny>512.or.density<1.or.bins_y<1.or.bins_y>4096.or.cx+radius>1) &
      error stop 'Invalid size or obstacle overlaps wake sample region'
   h=1._dp/ny
   wake_x=merge(2,1,jagged)
   call init_tunnel(g,3*ny,ny,h,[cx,cy],radius,speed,div_tol,jagged)
   call seed_tunnel()
   call open_output()
   allocate(filled((3-wake_x)*bins_y,bins_y),buf(2,n))
   step=0
   t=0
   call prepare_direct(g,b)
   call recover_disk(g,s)
   call record_step(0._dp,0._dp,0._dp)
   do frame=1,frames
      target=(frame-1)*frame_dt
      do while(t<target)
         ! Limit characteristic displacement by the largest MAC component.
         ! Split the remaining output interval evenly to avoid tiny last steps.
         bound=max(maxval(abs(g%u)),maxval(abs(g%v)))
         dt=(target-t)/max(1,ceiling((target-t)*bound/(cfl*h)))
         call step_tunnel(g,b,dt,div_tol)
         ! b includes extrapolated samples inside the solid, g does not.
         change=max(maxval(abs(g%u-b%u(:,0:ny-1)),mask=g%au>0), &
                    maxval(abs(g%v-b%v(0:g%nx-1,:)),mask=g%av>0))
         call prepare_direct(g,b)
         call recover_disk(g,s)
         call move_particles(t,t+dt)
         t=t+dt
         if (target-t<=32*epsilon(t)*max(frame_dt,target)) t=target
         step=step+1
         call record_step(dt,dt*bound/h,change)
      end do
      do group=1,2
         call snapshot(group)
      end do
      if (any(active+hits+escaped/=count(born<=t))) error stop 'Particle accounting mismatch'
      write(stats,'(*(g0,:,","))') frame,t,count(born<=t),(active(k),hits(k),escaped(k),empty(k),k=1,2)
      if (frame==1.or.mod(frame-1,10)==0.or.frame==frames) then
         print '(a,i4,a,i6,a,f7.3,a,2i7,a,2f9.5)', 'Frame ',frame,'  step ',step,'  t ',t,'  hits ',hits,'  empty ',empty
         flush(stats)
         flush(steps)
      end if
   end do
   close(steps)
   close(stats)
   close(stream)
contains
   subroutine seed_tunnel()
      ! A single blue-noise strip extends upstream by U*T. Map every upstream
      ! point to its exact arrival time, independent of the grid and CFL.
      real(dp), allocatable :: seeds(:,:)
      type(disk_field) :: other
      integer :: total,i,other_ny
      real(dp) :: travel,r
      travel=speed*frame_dt*(frames-1)
      if ((3+travel)*density>1.e7_dp) error stop 'Reduce seed density or run duration'
      total=nint((3+travel)*density)
      allocate(seeds(2,total))
      call seed_disk(seeds,seed,r,3+travel)
      seeds(1,:)=seeds(1,:)-travel
      if (jagged) then
         ! Concave corners can be cut on either side of the analytic wall.
         ! Seed the common fluid of the two target polygons on both grids.
         other_ny=merge(60,20,ny==20)
         call init_geometry(other,3*other_ny,other_ny,1._dp/other_ny,[cx,cy],radius,speed,div_tol,.true.)
      end if
      n=0
      do i=1,total
         if (jagged) then
            if (in_obstacle(g,seeds(:,i)).or.in_obstacle(other,seeds(:,i))) cycle
         else
            if (sum((seeds(:,i)-g%center)**2)<=radius**2) cycle
         end if
         n=n+1
         seeds(:,n)=seeds(:,i)
      end do
      allocate(pos(2,n,2),born(n),status(n,2))
      born=max(0._dp,-seeds(1,1:n)/speed)
      pos(:,1:n,1)=seeds(:,1:n)
      pos(1,:,1)=max(pos(1,:,1),0._dp)
      pos(:,:,2)=pos(:,:,1)
      status=ongoing
   end subroutine

   subroutine move_particles(start,finish)
      real(dp), intent(in) :: start,finish
      real(dp) :: next(2),elapsed,interval
      integer :: i,j
      do j=1,2
         do i=1,n
            if (status(i,j)/=ongoing.or.born(i)>=finish) cycle
            interval=finish-max(start,born(i))
            call next_point(g,b,s,method(j),pos(:,i,j),interval,next,elapsed,status(i,j))
            if (.not.all(ieee_is_finite(next)).or.any(next< -1.e-11_dp).or.next(2)>1+1.e-11_dp) &
               error stop 'Invalid particle position'
            pos(:,i,j)=next
         end do
      end do
   end subroutine

   subroutine snapshot(j)
      integer, intent(in) :: j
      integer :: i,ix,iy,m
      filled=.false.
      m=0
      do i=1,n
         if (born(i)>t.or.status(i,j)/=ongoing) cycle
         m=m+1
         buf(:,m)=real(pos(:,i,j),real32)
         if (pos(1,i,j)<wake_x) cycle
         ix=min(size(filled,1),1+int((pos(1,i,j)-wake_x)*bins_y))
         iy=min(bins_y,1+int(pos(2,i,j)*bins_y))
         filled(ix,iy)=.true.
      end do
      active(j)=m
      empty(j)=real(count(.not.filled),dp)/size(filled)
      do i=1,n
         if (status(i,j)/=halted) cycle
         m=m+1
         buf(:,m)=real(pos(:,i,j),real32)
      end do
      hits(j)=m-active(j)
      escaped(j)=count(status(:,j)==exited)
      write(stream) buf(:,1:m)
   end subroutine

   subroutine open_output()
      integer :: i
      open(newunit=out,file=trim(folder)//'/settings.nml',status='replace',action='write')
      write(out,nml=tunnel_experiment)
      close(out)
      open(newunit=out,file=trim(folder)//'/settings.csv',status='replace',action='write')
      write(out,'(a)') 'nx,ny,h,cx,cy,radius,speed,frames,frame_dt,seed,density,bins_y,jagged,wake_x'
      write(out,'(*(g0,:,","))') g%nx,ny,h,cx,cy,radius,speed,frames,frame_dt,seed,density,bins_y,merge(1,0,jagged),wake_x
      close(out)
      open(newunit=out,file=trim(folder)//'/segments.csv',status='replace',action='write')
      write(out,'(a)') 'x1,y1,x2,y2,body'
      do i=1,g%nseg
         write(out,'(*(g0,:,","))') g%p1(:,i),g%p2(:,i),g%owner(i)
      end do
      close(out)
      open(newunit=stream,file=trim(folder)//'/positions.bin',status='replace',action='write', &
           access='stream',form='unformatted')
      open(newunit=stats,file=trim(folder)//'/frames.csv',status='replace',action='write')
      write(stats,'(a)') 'frame,time,released,active_b,hit_b,exit_b,empty_b,active_c,hit_c,exit_c,empty_c'
      open(newunit=steps,file=trim(folder)//'/steps.csv',status='replace',action='write')
      write(steps,'(a)',advance='no') 'step,time,dt,cfl,div_before,div_after,face_error,wall_spread,wall_psi,'// &
                         'velocity_change,backsolves,wake_vorticity_rms,flux_error'
      write(steps,'(a)') trim(merge(',lower_psi,gap_flux','                   ',jagged))
   end subroutine

   subroutine record_step(delta,courant,dv)
      real(dp), intent(in) :: delta,courant,dv
      real(dp) :: flux_error,omega2,gap
      integer :: i,j,j1,j2
      ! All MAC stencils at interior nodes of the wake window are in fluid.
      omega2=0
      do j=1,ny-1
         do i=wake_x*ny+1,g%nx-1
            omega2=omega2+((g%v(i,j)-g%v(i-1,j)-g%u(i,j)+g%u(i,j-1))/h)**2
         end do
      end do
      flux_error=maxval(abs(h*sum(g%au*g%u,dim=2)-speed))
      write(steps,'(*(g0,:,","))',advance='no') step,t,delta,courant,g%div_before,g%div_after,s%face_error, &
           s%wall_spread,s%wall,dv,g%iterations,sqrt(omega2/(((3-wake_x)*ny-1)*(ny-1))),flux_error
      if (jagged) then
         i=ny
         j1=maxloc(g%body(i,:),dim=1,mask=g%body(i,:)==2,back=.true.)-1
         j2=maxloc(g%body(i,:),dim=1,mask=g%body(i,:)==1)-1
         if (j1<0.or.j1>=j2) error stop 'Unresolved gap at x=H'
         gap=h*sum(g%au(i,j1:j2-1)*g%u(i,j1:j2-1))
         if (abs(gap-(s%wall-s%wall_lower))>1.e-8_dp*speed) error stop 'Inconsistent gap flux'
         write(steps,'(",",g0,",",g0)') s%wall_lower,gap
      else
         write(steps,'(a)') ''
      end if
   end subroutine
end program
