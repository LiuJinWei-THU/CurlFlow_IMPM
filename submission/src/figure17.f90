! Figure 17: one Euler flow, two clouds of passive markers.
! Usage: figure17 existing_output_directory [settings.nml]
program figure17
   use mac_grid, only: dp,mac_field,init_grid
   use blue_noise, only: seed_disk
   use euler_step, only: drive,init_drive,advance,step_info,default_waves,modes
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   type(mac_field) :: g
   type(drive) :: f
   type(step_info) :: step
   integer :: n=20,particles=26053,frames=150,substeps=2,point_seed=1701,force_seed=446
   real(dp) :: frame_dt=1._dp/24,cfl=0.5_dp,div_tol=1.e-10_dp,peak=1._dp,sigma=0.1_dp,noise=0.30_dp
   logical :: save_all=.true.
   integer :: waves(2,modes)=default_waves
   real(dp) :: period_scale=1._dp
   namelist /experiment/ n,particles,frames,substeps,frame_dt,cfl,div_tol,point_seed,force_seed, &
                         peak,sigma,noise,waves,period_scale,save_all
   character(1024) :: out_dir,config,message
   real(dp), allocatable :: x(:,:,:)
   real(dp) :: t,target,dt_max,radius,cv(2),energy
   integer :: unit,ierr,frame,step_count,empty(2),largest(2),stat_file,step_file,pos_file
   logical :: save
   if (command_argument_count()<1 .or. command_argument_count()>2) &
      error stop 'Usage: figure17 existing_output_directory [settings.nml]'
   call get_command_argument(1,out_dir,status=ierr)
   if (ierr/=0 .or. len_trim(out_dir)==0) error stop 'Invalid output directory'
   if (command_argument_count()==2) then
      call get_command_argument(2,config,status=ierr)
      if (ierr/=0) error stop 'Invalid namelist path'
      open(newunit=unit,file=trim(config),status='old',action='read')
      read(unit,nml=experiment,iostat=ierr,iomsg=message)
      if (ierr/=0) then
         print '(a)',trim(message)
         error stop 'Bad experiment namelist'
      end if
      close(unit)
   end if
   if (n<2 .or. particles<1 .or. frames<2 .or. substeps<1) error stop 'Invalid sizes'
   if (.not.all(ieee_is_finite([frame_dt,cfl,div_tol,peak,sigma,noise]))) error stop 'Non-finite input'
   if (frame_dt<=0 .or. cfl<=0 .or. cfl>1 .or. div_tol<=0) error stop 'Invalid time or solver limits'
   call init_grid(g,n,1._dp/n)
   if (noise>0 .and. any(2*abs(waves)>=n)) error stop 'Choose forcing below the Nyquist limit'
   call init_drive(f,peak,sigma,noise,force_seed,waves)
   if (period_scale<=0 .or. .not.ieee_is_finite(period_scale)) error stop 'Invalid forcing period'
   f%omega=f%omega/period_scale
   allocate(x(2,particles,2))
   call seed_disk(x(:,:,1),point_seed,radius)
   x(:,:,2)=x(:,:,1)
   open(newunit=unit,file=trim(out_dir)//'/settings.nml',status='replace',action='write')
   write(unit,nml=experiment)
   close(unit)
   open(newunit=step_file,file=trim(out_dir)//'/steps.csv',status='replace',action='write')
   open(newunit=stat_file,file=trim(out_dir)//'/frames.csv',status='replace',action='write')
   open(newunit=pos_file,file=trim(out_dir)//'/positions.bin',status='replace',action='write', &
        access='stream',form='unformatted')
   write(step_file,'(a)') 'step,frame,time,dt,cfl,cg_iters,div_before,div_after,face_error,wall_error,cfl_retries,box_retries'
   write(stat_file,'(a)') 'frame,time,n,particles,saved,energy,bilinear_cv,bilinear_empty,bilinear_max,'// &
                          'curl_cv,curl_empty,curl_max'

   t=0
   step_count=0
   print '(a,i0,a,i0,a,f10.7)', 'Grid ',n,'; paired tracers ',particles,'; disk radius ',radius
   print '(a)', 'Frame   Time        Bilinear: CV empty peak     Curl-Flow: CV empty peak'
   do frame=1,frames
      ! Frame 1 is exactly the original cloud, before the first Euler step.
      target=(frame-1)*frame_dt
      do while (target-t>32*epsilon(t)*max(frame_dt,target))
         dt_max=min(frame_dt/substeps,target-t)
         call advance(g,x,f,t,dt_max,cfl,div_tol,step)
         if (t+step%dt<=t) error stop 'Step too small'
         t=t+step%dt
         step_count=step_count+1
         write(step_file,'(*(g0,:,","))') step_count,frame,t,step%dt,step%cfl,step%iterations, &
            step%div_before,step%div_after,step%face_error,step%wall_error,step%cfl_retries,step%box_retries
      end do
      t=target
      save=save_all .or. any(frame==[1,50,100,frames])
      if (save) write(pos_file) x
      call density(x(:,:,1),3*n,cv(1),empty(1),largest(1))
      call density(x(:,:,2),3*n,cv(2),empty(2),largest(2))
      energy=0.5_dp*g%h**2*(sum(g%u(:,0:n-1)**2)+sum(g%v(0:n-1,:)**2))
      write(stat_file,'(*(g0,:,","))') frame,t,n,particles,merge(1,0,save),energy, &
         cv(1),empty(1),largest(1),cv(2),empty(2),largest(2)
      if (any(frame==[1,50,100,frames])) print '(i5,f10.5,2(4x,f10.5,2i6))', &
         frame,t,cv(1),empty(1),largest(1),cv(2),empty(2),largest(2)
   end do
   close(step_file)
   close(stat_file)
   close(pos_file)
   print '(a,i0)', 'Accepted substeps: ',step_count
contains
   subroutine density(cloud,bins,variation,vacant,peak_count)
      real(dp), intent(in) :: cloud(:,:)
      integer, intent(in) :: bins
      real(dp), intent(out) :: variation
      integer, intent(out) :: vacant,peak_count
      integer :: hist(0:bins-1,0:bins-1),ij(2),k
      real(dp) :: mean
      if (.not.all(ieee_is_finite(cloud)) .or. any(cloud<0) .or. any(cloud>1)) error stop 'Invalid particle'
      hist=0
      do k=1,size(cloud,2)
         ij=min(int(bins*cloud(:,k)),bins-1)
         hist(ij(1),ij(2))=hist(ij(1),ij(2))+1
      end do
      mean=real(size(cloud,2),dp)/size(hist)
      variation=sqrt(sum((hist-mean)**2)/size(hist))/mean
      vacant=count(hist==0)
      peak_count=maxval(hist)
   end subroutine
end program
