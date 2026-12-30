! Figure 19. One shared Euler flow for passive tracers, two independent
! FLIP flows. The methods use identical arrivals, time steps and contacts.
program figure19
   use iso_fortran_env, only: real32
   use ieee_arithmetic, only: ieee_is_finite
   use mac_grid, only: dp
   use blue_noise, only: seed_disk
   use disk_grid, only: disk_field,init_geometry,in_obstacle
   use tunnel_flow, only: init_tunnel,step_tunnel
   use disk_direct, only: direct_samples,prepare_direct,sample_direct
   use disk_curl, only: disk_stream,recover_disk
   use disk_trace, only: next_point,ongoing,halted,exited
   use flip_transfer, only: flip_stats,seed_flip,step_flip,ppc
   implicit none
   integer :: ny=20,frames=361,density=22500,seed=190217,bins_y=60
   real(dp) :: cx=0.63_dp,cy=0.42_dp,radius=0.30_dp,speed=1._dp
   real(dp) :: frame_dt=0.025_dp,cfl=0.5_dp,div_tol=1.e-11_dp
   logical :: jagged=.false.,flip=.false.
   ! Optional controls for comparing passive and FLIP runs without changing
   ! the advection, projection, transfer or collision routines.
   logical :: stratified=.false.,save_mac=.false.
   integer :: fixed_substeps=0
   namelist /tunnel_experiment/ ny,cx,cy,radius,speed,frames,frame_dt,cfl,div_tol,density,seed,bins_y,jagged,flip, &
                                stratified,fixed_substeps,save_mac
   character(1024) :: folder,config
   character, parameter :: method(2)=['a','c']  ! use the Figure 9 halt policy for both
   type :: flow_state
      type(disk_field) :: grid
      type(direct_samples) :: direct
      type(disk_stream) :: curl
      type(flip_stats) :: transfer
      real(dp) :: change=0
      integer :: steps
   end type
   type(flow_state) :: flow(2)
   integer :: out,stats,stream,ios,n,frame,step,group,k,cases
   integer :: fields,remaining
   integer :: active(2),hits(2),escaped(2),wake_x
   integer, allocatable :: status(:,:)
   real(dp) :: h,t,dt,target,bound,empty(2)
   real(dp), allocatable :: pos(:,:,:),born(:),velocity(:,:,:)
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
   if (ny<8.or.ny>512) error stop 'Invalid grid size'
   if (fixed_substeps<0) error stop 'Invalid fixed substep count'
   stratified=stratified.or.flip
   if (stratified) density=ppc*ny*ny
   if (bins_y==0) bins_y=ny
   if (density<1.or.bins_y<1.or.bins_y>4096.or.(.not.jagged.and.cx+radius>1)) &
      error stop 'Invalid size or obstacle overlaps wake sample region'
   h=1._dp/ny
   wake_x=merge(2,1,jagged)
   cases=merge(2,1,flip)
   call init_tunnel(flow(1)%grid,3*ny,ny,h,[cx,cy],radius,speed,div_tol,jagged)
   if (flip) flow(2)%grid=flow(1)%grid
   call seed_tunnel(flow(1)%grid)
   call open_output(flow(1)%grid)
   allocate(filled((3-wake_x)*bins_y,bins_y),buf(2,n))
   step=0
   t=0
   do group=1,cases
      call prepare_direct(flow(group)%grid,flow(group)%direct)
      call recover_disk(flow(group)%grid,flow(group)%curl)
      call record_step(flow(group),0._dp,0._dp)
   end do
   if (flip) then
      allocate(velocity(2,n,2))
      do k=1,n
         velocity(:,k,1)=[speed,0._dp]
         if (born(k)<=0) velocity(:,k,1)=sample_direct(flow(1)%grid,flow(1)%direct,pos(:,k,1))
      end do
      velocity(:,:,2)=velocity(:,:,1)
   end if
   do frame=1,frames
      target=(frame-1)*frame_dt
      remaining=fixed_substeps
      do while(t<target)
         ! Limit characteristic displacement by the largest MAC component.
         ! Split the remaining output interval evenly to avoid tiny last steps.
         bound=0
         do group=1,cases
            associate(g=>flow(group)%grid)
               bound=max(bound,maxval(abs(g%u)),maxval(abs(g%v)))
            end associate
         end do
         if (fixed_substeps>0) then
            if (remaining<1) error stop 'Incorrect fixed step schedule'
            dt=(target-t)/remaining
            if (dt*bound/h>cfl+64*epsilon(dt)) error stop 'Fixed substeps violate CFL limit'
            remaining=remaining-1
         else
            dt=(target-t)/max(1,ceiling((target-t)*bound/(cfl*h)))
         end if
         if (dt<=epsilon(t)*max(1._dp,t)) error stop 'Tunnel time step underflow'
         do group=1,cases
            call advance(flow(group),group)
         end do
         do group=1,2
            call move_particles(flow(min(group,cases)),group,t,t+dt)
         end do
         t=t+dt
         if (target-t<=32*epsilon(t)*max(frame_dt,target)) t=target
         step=step+1
         do group=1,cases
            call record_step(flow(group),dt,dt*bound/h)
         end do
      end do
      if (frame>1.and.remaining/=0) error stop 'Incomplete fixed step schedule'
      if (save_mac) then
         ! Each frame: one shared passive field, or FLIP direct then curl.
         do group=1,cases
            write(fields) flow(group)%grid%u,flow(group)%grid%v
         end do
      end if
      do group=1,2
         call snapshot(group)
      end do
      if (any(active+hits+escaped/=count(born<=t))) error stop 'Particle accounting mismatch'
      write(stats,'(*(g0,:,","))') frame,t,count(born<=t),(active(k),hits(k),escaped(k),empty(k),k=1,2)
      if (frame==1.or.mod(frame-1,10)==0.or.frame==frames) then
         print '(a,i4,a,i6,a,f7.3,a,2i7,a,2f9.5)', 'Frame ',frame,'  step ',step,'  t ',t,'  hits ',hits,'  empty ',empty
         flush(stats)
         do group=1,cases
            flush(flow(group)%steps)
         end do
      end if
   end do
   do group=1,cases
      close(flow(group)%steps)
   end do
   close(stats)
   close(stream)
   if (save_mac) close(fields)
contains
   subroutine advance(f,j)
      type(flow_state), intent(inout) :: f
      integer, intent(in) :: j
      associate(g=>f%grid,b=>f%direct)
         if (flip) then
            call step_flip(g,b,dt,div_tol,t,born,status(:,j),pos(:,:,j),velocity(:,:,j),f%transfer)
         else
            call step_tunnel(g,b,dt,div_tol)
         end if
         ! Compare only open faces. The old array includes slip extensions.
         f%change=max(maxval(abs(g%u-b%u(:,0:ny-1)),mask=g%au>0), &
                      maxval(abs(g%v-b%v(0:g%nx-1,:)),mask=g%av>0))
         call prepare_direct(g,b)
         call recover_disk(g,f%curl)
      end associate
   end subroutine

   subroutine seed_tunnel(g)
      type(disk_field), intent(in) :: g
      ! A single blue-noise strip extends upstream by U*T. Map every upstream
      ! point to its exact arrival time, independent of the grid and CFL.
      real(dp), allocatable :: seeds(:,:)
      type(disk_field) :: other
      integer :: total,i,other_ny
      real(dp) :: travel,r
      travel=speed*frame_dt*(frames-1)
      if ((3+travel)*density>1.e7_dp) error stop 'Reduce seed density or run duration'
      if (stratified) then
         call seed_flip(g,travel,seed,seeds)
         total=size(seeds,2)
      else
         total=nint((3+travel)*density)
         allocate(seeds(2,total))
         call seed_disk(seeds,seed,r,3+travel)
         seeds(1,:)=seeds(1,:)-travel
      end if
      if (jagged.and..not.stratified) then
         ! Concave corners can be cut on either side of the analytic wall.
         ! Seed the common fluid of the two target polygons on both grids.
         other_ny=merge(60,20,ny==20)
         call init_geometry(other,3*other_ny,other_ny,1._dp/other_ny,[cx,cy],radius,speed,div_tol,.true.)
      end if
      n=0
      do i=1,total
         if (stratified) then
            if (seeds(1,i)<-travel.or.in_obstacle(g,seeds(:,i))) cycle
         else if (jagged) then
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

   subroutine move_particles(f,j,start,finish)
      type(flow_state), intent(in) :: f
      integer, intent(in) :: j
      real(dp), intent(in) :: start,finish
      real(dp) :: next(2),elapsed,interval
      integer :: i
      do i=1,n
         if (status(i,j)/=ongoing.or.born(i)>=finish) cycle
         interval=finish-max(start,born(i))
         call next_point(f%grid,f%direct,f%curl,method(j),pos(:,i,j),interval,next,elapsed,status(i,j))
         if (.not.all(ieee_is_finite(next)).or.any(next< -1.e-11_dp).or.next(2)>1+1.e-11_dp) &
            error stop 'Invalid particle position'
         pos(:,i,j)=next
         if (flip.and.status(i,j)==halted) velocity(:,i,j)=0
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

   subroutine open_output(g)
      type(disk_field), intent(in) :: g
      integer :: i
      open(newunit=out,file=trim(folder)//'/settings.nml',status='replace',action='write')
      write(out,nml=tunnel_experiment)
      close(out)
      open(newunit=out,file=trim(folder)//'/settings.csv',status='replace',action='write')
      write(out,'(a)') 'nx,ny,h,cx,cy,radius,speed,frames,frame_dt,seed,density,bins_y,jagged,wake_x,flip,ppc'
      write(out,'(*(g0,:,","))') g%nx,ny,h,cx,cy,radius,speed,frames,frame_dt,seed,density,bins_y, &
           merge(1,0,jagged),wake_x,merge(1,0,flip),merge(ppc,0,stratified)
      close(out)
      open(newunit=out,file=trim(folder)//'/segments.csv',status='replace',action='write')
      write(out,'(a)') 'x1,y1,x2,y2,body'
      do i=1,g%nseg
         write(out,'(*(g0,:,","))') g%p1(:,i),g%p2(:,i),g%owner(i)
      end do
      close(out)
      open(newunit=stream,file=trim(folder)//'/positions.bin',status='replace',action='write', &
           access='stream',form='unformatted')
      if (save_mac) open(newunit=fields,file=trim(folder)//'/mac.bin',status='replace',action='write', &
                         access='stream',form='unformatted')
      open(newunit=stats,file=trim(folder)//'/frames.csv',status='replace',action='write')
      write(stats,'(a)') 'frame,time,released,active_b,hit_b,exit_b,empty_b,active_c,hit_c,exit_c,empty_c'
      do i=1,cases
         call open_steps(flow(i)%steps,merge('/steps.csv  ','/steps_c.csv',i==1))
      end do
   end subroutine

   subroutine open_steps(unit,suffix)
      integer, intent(out) :: unit
      character(*), intent(in) :: suffix
      character(300) :: header
      open(newunit=unit,file=trim(folder)//trim(suffix),status='replace',action='write')
      header='step,time,dt,cfl,div_before,div_after,face_error,wall_spread,wall_psi,'// &
             'velocity_change,backsolves,wake_vorticity_rms,flux_error'
      if (jagged) header=trim(header)//',lower_psi,gap_flux'
      if (flip) header=trim(header)//',contributors,empty_cells,fallback_faces,peak_speed,mean_energy'
      write(unit,'(a)') trim(header)
   end subroutine

   subroutine record_step(f,delta,courant)
      type(flow_state), intent(in) :: f
      real(dp), intent(in) :: delta,courant
      real(dp) :: flux_error,omega2,gap
      integer :: i,j,j1,j2
      associate(g=>f%grid,s=>f%curl,steps=>f%steps,dv=>f%change)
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
         write(steps,'(",",g0,",",g0)',advance='no') s%wall_lower,gap
      end if
      if (flip) then
         associate(a=>f%transfer)
            write(steps,'(5(",",g0))',advance='no') a%contributors,a%empty_cells,a%fallback_faces,a%peak_speed,a%mean_energy
         end associate
      end if
      write(steps,'(a)') ''
      end associate
   end subroutine
end program
