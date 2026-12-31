! Long-channel mode of mac_impm. All integration is in D,U units.
module ce_run
   use iso_fortran_env, only: real32,output_unit,int64
   use ieee_arithmetic, only: ieee_is_finite
   use mac_grid, only: dp
   use disk_grid, only: disk_field
   use disk_curl, only: disk_stream
   use ce_projection
   use ce_material
   use ce_transport
   implicit none
   private
   public :: run_ce14
contains
   subroutine run_ce14(folder)
      character(*),intent(in) :: folder
      type(disk_field) :: g
      type(disk_stream) :: s
      type(ce_system) :: op
      type(particles) :: p
      type(grid_work) :: z
      integer :: ny,steps,stride,last_frame,split_every,threads,seed,log_every,sample_every
      real(dp) :: re,dt,pic,jitter
      character :: method
      character(18) :: probe_header
      logical :: direct
      namelist /ce_case/ ny,steps,stride,last_frame,split_every,threads,seed,log_every,sample_every,re,dt,pic,jitter,method
      integer :: step,guards,missing,empty,wet,io,fd,fh,fr,ff,pw,record,n
      integer(int64) :: tick,start,rate,allguards
      real(dp) :: t,slip0,slip,minimum,increment,loss,probe(2),cfl,maxvel,res(2),balance,elapsed,react(2),wp
      real(dp),allocatable :: co(:,:),initial(:),ext(:)
      real(real32),allocatable :: points(:,:)
      logical :: split
      ny=0
      steps=0
      stride=1
      last_frame=0
      split_every=0
      threads=1
      seed=140100
      log_every=100
      sample_every=1
      re=100
      dt=0
      pic=.01_dp
      jitter=.01_dp
      method='C'
      open(newunit=io,file=trim(folder)//'/input.nml',status='old',action='read')
      read(io,nml=ce_case)
      close(io)
      if(method/='D'.and.method/='C') error stop 'CE14 selects C or D'
      direct=method=='D'
      probe_header='w_curl,u_curl'
      if(direct) probe_header='w_direct,u_direct'
      if(ny<80.or.ny>600.or.steps<1.or.min(stride,sample_every,log_every)<1) error stop 'Invalid CE case'
      if(re<=0.or.dt<=0.or.dt*ny/10>.32_dp.or.dt*(ny/10._dp)**2/re>.11_dp) error stop 'CE step too large'
      if(pic<0.or.pic>1.or.jitter<0.or.jitter>.21_dp.or.split_every<0) error stop 'CE transfer parameters'
      if(last_frame>steps.or.mod(last_frame,stride)/=0) error stop 'CE output times'
      call system_clock(start,rate)
      call init_ce(folder,ny,g,op)
      allocate(co(3,0:op%nfit-1),initial(op%nfaces),ext(op%nfaces))
      call read_grid(g,initial)
      call project_ce(g,op,initial,slip0,slip,react)
      call fit_ce(op,initial,co)
      ext=initial
      call ce_recover(g,s,co)
      call launch(g,op,ext,p,z,seed,jitter,threads)
      deallocate(initial,ext)
      allocate(points(3,size(p%mass)))
      open(newunit=fd,file=trim(folder)//'/probes.csv',status='new')
      open(newunit=fh,file=trim(folder)//'/frames.csv',status='new')
      open(newunit=fr,file=trim(folder)//'/mac.bin',status='new',form='unformatted',access='stream')
      open(newunit=ff,file=trim(folder)//'/points.bin',status='new',form='unformatted',access='stream')
      open(newunit=pw,file=trim(folder)//'/geometry.bin',status='new',form='unformatted',access='stream')
      write(pw) g%au,g%av
      close(pw)
      write(fd,'(a)') 'step,T,t_s,w_mp,'//trim(probe_header)//',div,slip_in,slip_out,outflow_error,'// &
                      'wall_n,wall_t,wall_spread,'// &
                      'reaction_x,reaction_z,max_vel,cfl,max_visc_inc,dissipation,min_mass,missing,guards,n,split'
      write(fh,'(a)') 'frame,step,T,t_s,active,initial,born,exited,split,empty,full_cells,mass_error,guard,minimum_gap'
      t=0
      record=0
      allguards=0
      missing=0
      increment=0
      loss=0
      minimum=0
      call coverage(g,p,z,.false.,empty,wet)
      write(output_unit,'(a,5(i0,1x))') 'CE14 '//method//': nx ny particles constraints threads ',g%nx,g%ny,p%number, &
                                          op%tangent%rows,z%threads
      do step=0,steps
         t=step*dt
         if(step>0) then
            call scatter(g,op,p,z,missing,minimum)
            call viscous(g,op,p,z,dt,re,increment,loss)
            call project_ce(g,op,z%u,slip0,slip,react)
            call fit_ce(op,z%u,co)
            z%new=z%u
            call ce_recover(g,s,co)
            call gather_move(g,s,co,p,z,dt,pic,guards,direct)
            allguards=allguards+guards
            call arrivals(g,p,t)
            split=split_every>0.and.mod(step,max(split_every,1))==0
            if(split.or.mod(step,stride)==0) call coverage(g,p,z,split,empty,wet)
            if(split.and.mod(step,stride)==0) call coverage(g,p,z,.false.,empty,wet)
         end if
         maxvel=maxval(abs(z%u))
         cfl=maxvel*dt/g%h
         if(cfl>.8_dp.or..not.ieee_is_finite(cfl)) then
            print *, 'Unstable step, max|u|, viscous increment ',step,maxvel,increment
            error stop 'CE CFL limit'
         end if
         if(mod(step,sample_every)==0) then
            if(direct) then
               call ce_direct(g,[7._dp,5._dp],probe)
            else
               call ce_sample(g,s,co,[7._dp,5._dp],probe)
            end if
            wp=particle_probe(g,p)
            if(abs(wp)>100.or..not.ieee_is_finite(wp)) error stop 'Probe lacks material support'
            call wall_residual(g,s,co,res,direct)
            write(fd,'(*(g0,:,","))') step,t,2*t,wp,probe(2),probe(1),g%div_after,slip0,slip, &
               abs(sum(g%u(g%nx,:))/ny-1),res,s%wall_spread,react,maxvel,cfl,increment,loss,minimum, &
               missing,allguards,p%number,p%inserted
         end if
         if(step<=last_frame.and.mod(step,stride)==0) then
            n=p%number
            record=record+1
            balance=sum(p%mass(:n))+p%departed-(p%initial+p%born)
            if(abs(balance)>1.e-6_dp.or.n/=p%initial+p%born+p%inserted-p%exited) error stop 'CE material budget'
            if(.not.all(ieee_is_finite(p%v(:,:n)))) error stop 'Invalid carried velocity'
            write(fh,'(*(g0,:,","))') record,step,t,2*t,n,p%initial,p%born,p%exited,p%inserted,empty,wet, &
               balance,allguards,sqrt(minval((p%x(1,:n)-5.5_dp)**2+(p%x(2,:n)-5._dp)**2))-.5_dp
            points(1:2,:n)=real(p%x(:,:n),real32)
            points(3,:n)=real(p%tag(:n),real32)
            write(ff) points(:,:n)
            write(fr) real(g%u,real32),real(g%v,real32)
            flush(fh)
         end if
         if(mod(step,log_every)==0.or.step==steps) then
            call system_clock(tick)
            elapsed=real(tick-start,dp)/rate
            write(output_unit,'(a,i0,a,f8.3,a,f8.4,a,f7.3,a,es10.3,a,i0,a,i0,a,f11.2)') &
               'step ',step,'  T=',t,'  w/U=',wp,'  peak=',maxvel,'  div=',g%div_after, &
               '  empty=',empty,'  guards=',allguards,'  seconds=',elapsed
            flush(output_unit)
            flush(fd)
         end if
      end do
      close(fd)
      close(fh)
      close(fr)
      close(ff)
   end subroutine
end module
