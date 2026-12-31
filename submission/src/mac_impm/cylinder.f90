! Fig. 19 geometry and arrival process. Run one independent case per invocation.
program mac_impm
   use iso_fortran_env, only: real32
   use ce_run, only: run_ce14
   use ieee_arithmetic, only: ieee_is_finite
   use mac_grid, only: dp
   use disk_grid, only: disk_field,in_obstacle
   use disk_direct, only: direct_samples,prepare_direct
   use disk_curl, only: disk_stream,recover_disk
   use tunnel_flow, only: init_tunnel
   use flip_transfer, only: seed_flip,ppc
   use impm_transfer, only: predict_project,initial_velocity,pic,rho
   use impm_transport, only: move,wall_error
   implicit none
   type(disk_field) :: g
   type(direct_samples) :: f
   type(disk_stream) :: s
   character(512) :: folder,config,policy,option
   character :: method
   real(dp), parameter :: frame_dt=0.025_dp,speed=1._dp,cx=0.63_dp,cz=0.42_dp,radius=0.30_dp
   integer :: ny=20,frames=361,substeps=5,seed=190217
   real(dp) :: nu=0.0006_dp
   namelist /cylinder_case/ ny,frames,substeps,seed,nu
   integer :: n,total,hits,escaped,held,frame,step,p,id,k,j,io,out,history,fields,nx,missing,max_missing
   integer, allocatable :: ids(:),frozen_ids(:)
   real(dp) :: h,t,dt,volume,travel,power,max_div,max_cfl,loss,peak,interval,max_wall_diff
   real(dp), allocatable :: seeds(:,:),x(:,:),vel(:,:),frozen(:,:),born(:)
   logical :: hit,hold
   integer :: probe
   logical, allocatable :: touched(:)

   if (command_argument_count()==2) then
      call get_command_argument(1,option)
      if (trim(option)=='--ce14') then
         call get_command_argument(2,folder)
         call run_ce14(trim(folder))
         stop
      end if
   end if
   if (command_argument_count()<4.or.command_argument_count()>5) &
      error stop 'mac_impm folder case.nml A|B|C|D halt|slide [--probe]'
   probe=0
   if (command_argument_count()==5) then
      call get_command_argument(5,option)
      if (option/='--probe') error stop 'Unknown audit option'
   end if
   call get_command_argument(1,folder)
   call get_command_argument(2,config)
   call get_command_argument(3,method,status=io)
   if (io/=0.or.index('ABCD',method)==0) error stop 'Invalid method'
   call get_command_argument(4,policy)
   if (policy/='halt'.and.policy/='slide') error stop 'Invalid contact'
   hold=policy=='halt'
   open(newunit=io,file=config,status='old',action='read')
   read(io,nml=cylinder_case)
   close(io)
   if (ny<12.or.ny>128.or.frames<2.or.frames>1001.or.substeps<1.or.nu<0) error stop 'Bad case'
   h=1._dp/ny
   nx=3*ny
   dt=frame_dt/substeps
   if (dt*nu/h**2>0.1_dp) error stop 'Reduce viscous step'
   travel=(frames-1)*frame_dt*speed
   volume=h*h/ppc
   call init_tunnel(g,nx,ny,h,[cx,cz],radius,speed,1.e-11_dp)
   call prepare_direct(g,f)
   call recover_disk(g,s)
   call seed_flip(g,travel,seed,seeds)
   total=size(seeds,2)
   allocate(x(2,total),vel(2,total),frozen(2,total),born(total),ids(total),frozen_ids(total),touched(total))
   touched=.false.
   born=huge(dt)
   n=0
   do id=1,total
      if (in_obstacle(g,seeds(:,id)).or.seeds(1,id)<-travel) cycle
      born(id)=max(0._dp,-seeds(1,id)/speed)
      if (born(id)>0) cycle
      n=n+1
      ids(n)=id
      x(:,n)=seeds(:,id)
      vel(:,n)=initial_velocity(g,f,x(:,n))
   end do
   open(newunit=io,file=trim(folder)//'/case.csv',status='new')
   write(io,'(a)') 'method,policy,nx,ny,h,cx,cz,radius,U,rho,nu,pic,ppc,seed,frames,frame_dt,substeps,dt'
   write(io,'(*(g0,:,","))') method,trim(policy),nx,ny,h,cx,cz,radius,speed,rho,nu,pic,ppc,seed,frames,frame_dt,substeps,dt
   close(io)
   open(newunit=io,file=trim(folder)//'/wall.csv',status='new')
   do k=1,g%nseg
      write(io,'(*(g0,:,","))') g%p1(:,k),g%p2(:,k)
   end do
   close(io)
   open(newunit=out,file=trim(folder)//'/points.bin',status='new',access='stream',form='unformatted')
   open(newunit=fields,file=trim(folder)//'/mac.bin',status='new',access='stream',form='unformatted')
   if (command_argument_count()==5) &
      open(newunit=probe,file=trim(folder)//'/faces.bin',status='new',access='stream',form='unformatted')
   open(newunit=history,file=trim(folder)//'/history.csv',status='new')
   write(history,'(a)') 'frame,time,born,active,held,exited,hit_unique,events,empty_wake,wall_rms,'// &
      'max_div,max_cfl,max_missing,max_wall_spread,dissipation,kinetic,peak_speed'
   t=0
   step=0
   hits=0
   held=0
   escaped=0
   do frame=1,frames
      max_div=g%div_after
      max_wall_diff=s%wall_spread
      max_missing=0
      max_cfl=0
      loss=0
      do j=1,merge(0,substeps,frame==1)
         call predict_project(g,f,x(:,:n),vel(:,:n),dt,nu,volume,power,missing,probe)
         call recover_disk(g,s)
         peak=max(maxval(abs(g%u)),maxval(abs(g%v)))
         max_cfl=max(max_cfl,dt*peak/h)
         if (max_cfl>0.5_dp+1.e-12_dp) error stop 'CFL > 0.5, increase substeps'
         max_missing=max(max_missing,missing)
         max_div=max(max_div,g%div_after)
         max_wall_diff=max(max_wall_diff,s%wall_spread)
         loss=loss+power*dt
         step=step+1
         ! The entry time and seed ID do not depend on the evolving flow.
         do id=1,total
            if (born(id)<=t.or.born(id)>step*dt) cycle
            n=n+1
            ids(n)=id
            x(:,n)=[0._dp,seeds(2,id)]
            vel(:,n)=[speed,0._dp]
         end do
         p=1
         do while(p<=n)
            id=ids(p)
            interval=step*dt-max(t,born(id))
            call move(g,f,s,method,hold,x(:,p),vel(:,p),interval,hit)
            if (hit) then
               touched(id)=.true.
               hits=hits+1
            end if
            if (hit.and.hold) then
               held=held+1
               frozen(:,held)=x(:,p)
               frozen_ids(held)=id
            else if (x(1,p)>=3) then
               escaped=escaped+1
            else
               if (.not.all(ieee_is_finite(x(:,p))).or.any(x(:,p)<-1.e-11_dp).or.x(2,p)>1+1.e-11_dp) &
                  error stop 'Invalid active particle'
               if (in_obstacle(g,x(:,p))) error stop 'Penetration after collision response'
               p=p+1
               cycle
            end if
            x(:,p)=x(:,n)
            vel(:,p)=vel(:,n)
            ids(p)=ids(n)
            n=n-1
         end do
         t=step*dt
      end do
      call snapshot()
   end do
   close(out)
   close(fields)
   if (probe/=0) close(probe)
   close(history)
   print '(a,1x,a,a,i0,a,i0,a,i0)',method,trim(policy),' entered=',n+held+escaped,' touched=',count(touched),' active=',n
contains
   subroutine snapshot()
      logical :: occupied(ny:nx-1,0:ny-1)
      real(real32), allocatable :: records(:,:)
      integer :: i,iz,ip
      if (n+held+escaped/=count(born<=t)) error stop 'Material balance failed'
      allocate(records(5,n+held))
      occupied=.false.
      do ip=1,n
         i=min(nx-1,int(x(1,ip)/h))
         iz=min(ny-1,int(x(2,ip)/h))
         if (i>=ny) occupied(i,iz)=.true.
         records(:,ip)=real([x(:,ip),vel(:,ip),real(ids(ip),dp)],real32)
      end do
      do ip=1,held
         records(:,n+ip)=real([frozen(:,ip),0._dp,0._dp,-real(frozen_ids(ip),dp)],real32)
      end do
      write(out) records
      write(fields) g%u,g%v
      write(history,'(*(g0,:,","))') frame,t,n+held+escaped,n,held,escaped,count(touched),hits, &
         real(count(.not.occupied),dp)/size(occupied),wall_error(g,f,s,method),max_div,max_cfl,max_missing, &
         max_wall_diff,loss,0.5_dp*volume*rho*sum(vel(:,:n)**2),sqrt(maxval(sum(vel(:,:n)**2,dim=1)))
   end subroutine
end program
