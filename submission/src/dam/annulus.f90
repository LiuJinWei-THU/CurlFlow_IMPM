! Verification problem, not a change to the gas pressure or MPM update.
! Integrate exact directed edge fluxes on a graph with one excluded core.
! The inner and outer B-spline halos use the same analytic continuation.
program annulus
  use iso_fortran_env, only: dp=>real64
  use dam_curl, only: stream_grid, sample
  implicit none
  integer, parameter :: nt=512
  real(dp), parameter :: pi=acos(-1._dp), tau=2*pi, q=.1_dp, a=.5_dp, b=1.5_dp
  real(dp), parameter :: spin=1._dp, tfin=.5_dp, t0=-.25_dp, r0=.85_dp
  type field
    real(dp), allocatable :: psi(:,:), angle(:,:)
    real(dp) :: cut, residual, omega
  end type
  type(stream_grid) :: stencil
  type(field) :: ref, other, swirl
  integer :: n,m,k,l,i,j,um,uf,up,uv
  real(dp) :: h,x(2),e(2),u(2),v(2),w(2),s,r,er,scale,dr,err,err0,divm,div0,change,vr,vr0
  real(dp) :: y(2),y0(2),truth(2),flux,flux0,dt,eps
  character(1024) :: path
  if(command_argument_count()/=1) error stop 'usage: annulus output_directory'
  call get_command_argument(1,path)
  open(newunit=um,file=trim(path)//'/ring.csv',status='replace',action='write')
  open(newunit=uf,file=trim(path)//'/circles.csv',status='replace',action='write')
  open(newunit=up,file=trim(path)//'/crossing.csv',status='replace',action='write')
  open(newunit=uv,file=trim(path)//'/radial.csv',status='replace',action='write')
  write(um,'(a)') 'h,rel_l2,raw_rel_l2,max_div,raw_max_div,edge_residual,cut_change,seam_u,raw_seam_u,'// &
                 'analytic_u,rk_error,raw_rk_error'
  write(uf,'(a)') 'h,r,influx,raw_influx'
  write(up,'(a)') 'h,time,x,z,raw_x,raw_z,exact_x,exact_z'
  write(uv,'(a)') 'h,theta,r,ur,raw_ur,exact_ur'
  stencil%nx=2; stencil%nz=2
  allocate(stencil%c(0:2,0:2),stencil%level(0:2,0:2))
  stencil%level=0
  do l=3,6
    n=2**l; h=1._dp/n; m=2*n
    call recover(ref,0._dp,0._dp)
    call recover(other,1.217_dp,0._dp)
    call recover(swirl,0._dp,spin)
    ! Stratified equal-area samples. Offset the angles from grid axes.
    err=0; err0=0; scale=0; change=0; divm=0; div0=0; eps=h*1.e-5_dp
    do j=1,32
      r=sqrt(a*a+(b*b-a*a)*(j-.5_dp)/32)
      do i=1,2048
        s=tau*(i-.37_dp)/2048
        e=[cos(s),sin(s)]; x=r*e
        u=vel(ref,x,.true.); v=vel(ref,x,.false.); w=vel(other,x,.true.)
        change=max(change,norm2(w-u))
        dr=-q/(tau*r)
        err=err+sum((u-e*dr)**2); err0=err0+sum((v-e*dr)**2); scale=scale+dr*dr
        ! Differentiate the actual velocity within a single polynomial patch.
        if(maxval(abs(x/h-anint(x/h)))<.5_dp-2*eps/h) then
          divm=max(divm,abs(fd(x,.true.)))
          div0=max(div0,abs(fd(x,.false.)))
        end if
      end do
    end do
    do j=0,2
      r=a+j*.5_dp
      call integrate(r,flux,flux0)
      write(uf,'(*(es25.16e3,:,","))') h,r,flux,flux0
    end do
    do i=-500,500
      s=i*.001_dp; e=[cos(s),sin(s)]; x=a*e
      vr=dot_product(vel(ref,x,.true.),e); vr0=dot_product(vel(ref,x,.false.),e)
      write(uv,'(*(es25.16e3,:,","))') h,s,a,vr,vr0,-q/(tau*a)
    end do
    ! Solid rotation makes the particle cross the branch cut once.
    dt=tfin/nt
    y=r0*[cos(t0),sin(t0)]; y0=y
    do k=0,nt
      s=t0+spin*k*dt
      truth=sqrt(r0*r0-q*k*dt/pi)*[cos(s),sin(s)]
      write(up,'(*(es25.16e3,:,","))') h,k*dt,y,y0,truth
      if(k==nt) exit
      call advect(y,.true.)
      call advect(y0,.false.)
    end do
    u=vel(ref,[a,0._dp],.true.); v=vel(ref,[a,0._dp],.false.)
    divm=max(divm,abs(fd([a,0._dp],.true.)))
    div0=max(div0,abs(fd([a,0._dp],.false.)))
    er=max(ref%residual,other%residual,swirl%residual)
    write(um,'(*(es25.16e3,:,","))') h,sqrt(err/scale),sqrt(err0/scale),divm,div0,er,change, &
          u(1),v(1),-q/(tau*a),norm2(y-truth),norm2(y0-truth)
  end do
  close(um); close(uf); close(up); close(uv)
contains
  subroutine integrate(radius,lifted,raw)
    ! Split at every quadratic patch boundary x or z = (i+1/2)h.
    ! Eight-point Gauss-Legendre on each arc, including the narrow raw spike.
    real(dp),intent(in) :: radius
    real(dp),intent(out) :: lifted,raw
    real(dp),parameter :: xi(4)=[.1834346424956498_dp,.5255324099163290_dp,.7966664774136267_dp,.9602898564975363_dp]
    real(dp),parameter :: wt(4)=[.3626837833783620_dp,.3137066458778873_dp,.2223810344533745_dp,.1012285362903763_dp]
    real(dp) :: knots(0:2*m+1),cen,half,tmp,normal(2),alpha
    integer :: num,p,t,index,quad,sign
    num=nint(radius/h)
    knots(0)=0; knots(2*num+1)=pi/2
    do p=1,num
      tmp=asin((p-.5_dp)*h/radius)
      knots(p)=tmp; knots(num+p)=pi/2-tmp
    end do
    do p=2,2*num
      tmp=knots(p); t=p-1
      do while(knots(t)>tmp)
        knots(t+1)=knots(t); t=t-1
      end do
      knots(t+1)=tmp
    end do
    raw=0; lifted=0
    do quad=0,3
      do p=1,2*num+1
        cen=quad*pi/2+(knots(p)+knots(p-1))/2
        half=(knots(p)-knots(p-1))/2
        do index=1,4
          do sign=-1,1,2
            alpha=cen+sign*half*xi(index)
            normal=[cos(alpha),sin(alpha)]
            lifted=lifted-radius*half*wt(index)*dot_product(vel(ref,radius*normal,.true.),normal)
            raw=raw-radius*half*wt(index)*dot_product(vel(ref,radius*normal,.false.),normal)
          end do
        end do
      end do
    end do
  end subroutine

  subroutine recover(f,cut,omega)
    type(field),intent(out) :: f
    real(dp),intent(in) :: cut,omega
    integer,parameter :: ix(4)=[1,0,-1,0], iz(4)=[0,1,0,-1]
    integer :: head,tail,src(2),dst(2),d,wind,queue(2,(2*m+1)**2),p,t
    real(dp) :: angle,edge,target
    logical :: seen(-m:m,-m:m),valid(-m:m,-m:m)
    f%cut=cut; f%omega=omega; f%residual=0
    allocate(f%psi(-m:m,-m:m),f%angle(-m:m,-m:m))
    do t=-m,m
      do p=-m,m
        valid(p,t)=h*h*(p*p+t*t)>.20_dp**2
        if(valid(p,t)) f%angle(p,t)=modulo(atan2(real(t,dp),real(p,dp))-cut,tau)
      end do
    end do
    ! Only the base value is prescribed. Propagate edge integrals through
    ! the spanning tree. Every remaining edge checks cycle compatibility.
    head=1; tail=1; queue(:,1)=[m,0]; seen=.false.; seen(m,0)=.true.; f%psi(m,0)=0
    do while(head<=tail)
      src=queue(:,head); head=head+1
      do d=1,4
        dst=src+[ix(d),iz(d)]; p=dst(1); t=dst(2)
        if(any(abs(dst)>m)) cycle
        if(.not.valid(p,t)) cycle
        angle=atan2(real(src(1)*t-src(2)*p,dp),real(dot_product(src,dst),dp))
        edge=-q*angle/tau-.5_dp*omega*h*h*(sum(dst**2)-sum(src**2))
        wind=nint((f%angle(src(1),src(2))+angle-f%angle(p,t))/tau)
        target=f%psi(src(1),src(2))+edge+wind*q
        if(seen(p,t)) then
          f%residual=max(f%residual,abs(f%psi(p,t)-target))
        else
          f%psi(p,t)=target; seen(p,t)=.true.
          tail=tail+1; queue(:,tail)=dst
        end if
      end do
    end do
    if(any(seen.neqv.valid)) error stop 'annulus: disconnected support'
  end subroutine

  function vel(f,pos,lift) result(out)
    type(field),intent(in) :: f
    real(dp),intent(in) :: pos(2)
    logical,intent(in) :: lift
    integer :: id(2),p,t,ii,jj,wind
    real(dp) :: out(2),angle,local(2)
    angle=modulo(atan2(pos(2),pos(1))-f%cut,tau)
    id=floor(pos/h+.5_dp)
    do t=0,2
      do p=0,2
        ii=id(1)+p-1; jj=id(2)+t-1
        if(max(abs(ii),abs(jj))>m.or.h*h*(ii*ii+jj*jj)<=.2_dp**2) error stop 'annulus: invalid stencil'
        wind=0
        if(lift) wind=nint((angle-f%angle(ii,jj))/tau)
        stencil%c(p,t)=(f%psi(ii,jj)-q*wind)/h
      end do
    end do
    local=min(1.5_dp-spacing(1.5_dp),max(.5_dp,1+(pos/h-id)))
    out=sample(stencil,local(1),local(2))
  end function

  function fd(pos,lift) result(div)
    real(dp),intent(in) :: pos(2)
    logical,intent(in) :: lift
    real(dp) :: div,dpos(2),plus(2),minus(2)
    integer :: axis
    div=0
    do axis=1,2
      dpos=0; dpos(axis)=eps
      plus=vel(ref,pos+dpos,lift); minus=vel(ref,pos-dpos,lift)
      div=div+(plus(axis)-minus(axis))/(2*eps)
    end do
  end function

  subroutine advect(pos,lift)
    real(dp),intent(inout) :: pos(2)
    logical,intent(in) :: lift
    real(dp) :: temp(2),second(2)
    temp=pos+dt*vel(swirl,pos,lift)
    second=.75_dp*pos+.25_dp*(temp+dt*vel(swirl,temp,lift))
    pos=(pos+2*(second+dt*vel(swirl,second,lift)))/3
  end subroutine
end program
