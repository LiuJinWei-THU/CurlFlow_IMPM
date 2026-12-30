! Interface with the existing single-liquid MPM3D-F90 solver.
module dam_hooks
  use dam_curl
  use dam_delta, only: shift_once
  use ParticleData, only: particle_list,nb_particle,CurrentTime,EndTime,DT,istep
  use GridData, only: NumCellx,NumCellz,NumCelly,NGx,NGxy,DCell,SpanX,SpanZ
  implicit none
  private
  public :: dam_start,dam_prepare,dam_finish,dam_align,dam_velocity,dam_uses_curl
  logical :: dam_uses_curl=.false.,dump,quadratic,correct
  type(stream_grid) :: g
  integer :: nx,nz,unit,report,rate,frame
  real(8) :: next_time,cfl
  real(8),allocatable :: nodal(:,:,:),sdf(:,:),xp(:,:)
  logical,allocatable :: wet(:,:)
  logical :: sloshing=.false.,shift=.false.,backtrack=.false.
  integer :: motion
  real(8) :: gap=0.05d0,area_ratio
  real(8),allocatable :: transported(:,:),final_pos(:,:)
contains
  subroutine dam_start()
    character(32) :: name
    integer :: k
    if(NumCelly/=1.or.SpanX(1)/=0.or.SpanZ(1)/=0) error stop 'dam: need planar grid starting at zero'
    nx=NumCellx; nz=NumCellz
    call get_environment_variable('DAM_TRANSPORT',name)
    select case(trim(name))
    case('original','linear','curl','flux')
      dam_uses_curl=trim(name)/='original'
      quadratic=trim(name)/='linear'
      correct=trim(name)=='flux'
    case default
      error stop 'dam: expected DAM_TRANSPORT = original, linear, curl or flux'
    end select
    call get_environment_variable('DAM_RATE',name)
    read(name,*) rate
    if(rate<1.or.abs(nint(EndTime*rate)-EndTime*rate)>1.d-3) error stop 'dam: invalid output interval'
    call get_environment_variable('DAM_SLOSH',name)
    sloshing=trim(name)=='1'
    if(sloshing) then
      call get_environment_variable('DAM_SHIFT',name)
      if(trim(name)/='0'.and.trim(name)/='1') error stop 'dam: choose shift mode explicitly'
      shift=trim(name)=='1'
      call get_environment_variable('DAM_BACKTRACK',name)
      backtrack=trim(name)=='1'
      call get_environment_variable('DAM_WALL_GAP',name)
      if(len_trim(name)>0) read(name,*) gap
      area_ratio=particle_list(1)%VOL/DCell**3
      if(any(abs(particle_list(:nb_particle)%VOL/DCell**3-area_ratio)>1.d-10)) &
        error stop 'dam: expected equal particle volumes'
      if(abs(area_ratio-0.25d0)>1.d-8) error stop 'dam: expected four points per cell'
      allocate(transported(2,nb_particle),final_pos(2,nb_particle))
      open(newunit=motion,file='motion.bin',access='stream',form='unformatted',status='new',action='write')
      write(motion) 2501,nx,nz,nb_particle,merge(1,0,shift),DCell,area_ratio,gap
    end if
    ! MPM3D reads endtime in real32. Snap the *requested* integer frame
    ! count back to real64 to avoid a spurious last step for e.g. 0.6 s.
    EndTime=real(nint(EndTime*rate),8)/rate
    frame=1; next_time=1.d0/rate
    allocate(nodal(2,0:nx,0:nz),sdf(nx,nz),wet(nx,nz),xp(2,nb_particle))
    open(newunit=unit,file='flow.bin',access='stream',form='unformatted',status='new',action='write')
    write(unit) 2301,nx,nz,nb_particle,rate,merge(1,0,dam_uses_curl),DCell,EndTime
    write(unit) (particle_list(k)%Xp(1),particle_list(k)%Xp(3),k=1,nb_particle)
    open(newunit=report,file='steps.dat',status='new',action='write')
    write(report,'(a)') '# step time dt rk_cfl iters rel_edge_change graph_residual quad linear single nseg '// &
                        'normal_in normal_out press_residual grid_before grid_after'
  end subroutine

  subroutine dam_align()
    ! Only shorten steps. Respect the original maximum, CFL and viscosity limits.
    if(CurrentTime<EndTime) DT=min(DT,next_time-CurrentTime)
  end subroutine

  subroutine dam_prepare(vel,phi)
    real(8),intent(in) :: vel(:,:),phi(:)
    integer :: i,j,n,k,ic
    cfl=0
    dump=CurrentTime>=next_time-1.d-12.or.CurrentTime>=EndTime
    if(dump) then
      do k=1,nb_particle
        xp(:,k)=particle_list(k)%Xp(1:3:2)
      end do
    end if
    if(.not.dump.and..not.dam_uses_curl) return
    do j=0,nz
      do i=0,nx
        n=1+i+j*NGxy
        nodal(:,i,j)=0.5d0*(vel(1:3:2,n)+vel(1:3:2,n+NGx))
        if(maxval(abs(vel(:,n)-vel(:,n+NGx)))>1.d-7.or.abs(vel(2,n))>1.d-10) &
          error stop 'dam: loss of planar symmetry'
      end do
    end do
    sdf=reshape(phi,[nx,nz])
    if(dam_uses_curl) then
      ! Include pressure-inactive cells containing material. Thin sheets and
      ! single spray particles still require a supported RK stencil.
      wet=sdf<0
      do k=1,nb_particle
        ic=particle_list(k)%icell-1
        wet(1+mod(ic,nx),1+ic/nx)=.true.
      end do
      call recover(g,nodal,wet,quadratic)
      call fit_interface(g,nodal,sdf,correct)
    else
      g%iters=0; g%fit_error=0; g%residual=0; g%nquad=0; g%nlinear=0; g%none=0
      g%nseg=0; g%normal_in=0; g%normal_out=0
    end if
  end subroutine

  function dam_velocity(x) result(v)
    real(8),intent(in) :: x(3)
    real(8) :: v(3)
    v(1:3:2)=sample(g,x(1)/DCell,x(3)/DCell)
    v(2)=0
    cfl=max(cfl,DT*norm2(v)/DCell)
  end function

  subroutine record_motion(pressure,phi)
    ! The pressure belongs to the solve at the beginning of this RK step.
    ! The displacement audit stores every substep, including unsaved frames.
    real(8),intent(in) :: pressure(:),phi(:)
    real(8) :: q,coef
    integer :: k,limited
    q=0; coef=0; limited=0
    do k=1,nb_particle
      transported(:,k)=particle_list(k)%Xp(1:3:2)
    end do
    if(shift) then
      call shift_once(nx,nz,area_ratio,transported/DCell,gap,final_pos,q,coef,limited,backtrack)
      final_pos=final_pos*DCell
      do k=1,nb_particle
        particle_list(k)%Xp(1:3:2)=final_pos(:,k)
        particle_list(k)%XX(1:3:2)=final_pos(:,k)
      end do
    else
      final_pos=transported
    end if
    write(motion) istep,limited,CurrentTime,DT,q,coef,pressure(:nx),phi(:nx),final_pos
    if(shift) write(motion) transported
    if(CurrentTime>=EndTime) close(motion)
  end subroutine

  subroutine dam_finish(pressure,res,before,after,phi)
    real(8),intent(in) :: pressure(:),res,before,after,phi(:)
    integer :: k
    if(sloshing) call record_motion(pressure,phi)
    write(report,'(i0,3(1x,es23.15e3),1x,i0,2(1x,es23.15e3),4(1x,i0),5(1x,es23.15e3))') &
      istep,CurrentTime,DT,cfl,g%iters,g%fit_error,g%residual,g%nquad,g%nlinear,g%none, &
      g%nseg,g%normal_in,g%normal_out,res,before,after
    if(dump) then
      write(unit) istep,CurrentTime,DT,res,before,after,nodal,sdf,pressure,xp
      write(unit) (particle_list(k)%Xp(1),particle_list(k)%Xp(3),k=1,nb_particle)
      write(unit) (particle_list(k)%VXp(1),particle_list(k)%VXp(3),k=1,nb_particle)
      if(dam_uses_curl) write(unit) g%c
      frame=frame+1; next_time=real(frame,8)/rate
    end if
    if(CurrentTime>=EndTime) then
      close(unit); close(report)
    end if
  end subroutine
end module
