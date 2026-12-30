! One position correction after RK3. Baumgarten & Kamrin, IJNME 2023,
! doi:10.1002/nme.7217, eqs. (58)-(64). All coordinates here are in cells;
! area is the per-point reference area / h**2 (constant for this fluid).
module dam_delta
  use iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: excess_gradient, shift_once
contains
  subroutine excess_gradient(nx,nz,area,x,q,grad)
    integer,intent(in) :: nx,nz
    real(dp),intent(in) :: area,x(:,:)
    real(dp),intent(out) :: q,grad(:,:)
    real(dp) :: e(0:nx,0:nz),s,t
    integer :: k,i,j
    ! Negative integral of each Q1 basis function over the full tank.
    e=-1
    e(0,:)=-0.5_dp; e(nx,:)=-0.5_dp
    e(:,0)=0.5_dp*e(:,0); e(:,nz)=0.5_dp*e(:,nz)
    do k=1,size(x,2)
      if(any(x(:,k)<0).or.x(1,k)>=nx.or.x(2,k)>=nz) error stop 'delta: point outside grid'
      i=int(x(1,k)); j=int(x(2,k))
      s=x(1,k)-i; t=x(2,k)-j
      e(i,j)=e(i,j)+area*(1-s)*(1-t)
      e(i+1,j)=e(i+1,j)+area*s*(1-t)
      e(i,j+1)=e(i,j+1)+area*(1-s)*t
      e(i+1,j+1)=e(i+1,j+1)+area*s*t
    end do
    e=max(0.0_dp,e)
    q=sum(e*e)
    do k=1,size(x,2)
      i=int(x(1,k)); j=int(x(2,k))
      s=x(1,k)-i; t=x(2,k)-j
      grad(1,k)=2*area*((1-t)*(e(i+1,j)-e(i,j))+t*(e(i+1,j+1)-e(i,j+1)))
      grad(2,k)=2*area*((1-s)*(e(i,j+1)-e(i,j))+s*(e(i+1,j+1)-e(i+1,j)))
    end do
  end subroutine

  subroutine shift_once(nx,nz,area,x,gap,y,q,coef,limited,backtrack)
    integer,intent(in) :: nx,nz
    real(dp),intent(in) :: area,x(:,:),gap
    real(dp),intent(out) :: y(:,:),q,coef
    integer,intent(out) :: limited
    logical,optional,intent(in) :: backtrack
    real(dp) :: grad(2,size(x,2)),den,trial(2),box(2),test_q,work(2,size(x,2))
    integer :: k,attempt
    logical :: check
    check=.false.
    if(present(backtrack)) check=backtrack
    if(gap<1.e-7_dp.or.gap>=0.5_dp) error stop 'delta: invalid wall clearance'
    call excess_gradient(nx,nz,area,x,q,grad)
    den=sum(grad*grad)
    coef=0; limited=0; y=x
    if(q==0.or.den<=tiny(1.0_dp)) return
    coef=q/den
    box=[nx,nz]
    do attempt=0,12
      limited=0
      do k=1,size(x,2)
        trial=x(:,k)-coef*grad(:,k)
        ! Limit only motion towards a solid wall. A point already closer
        ! than gap after physical advection is never pushed away gratuitously.
        y(:,k)=max(min(x(:,k),gap),min(trial,max(x(:,k),box-gap)))
        if(any(y(:,k)/=trial)) limited=limited+1
      end do
      if(.not.check) return
      ! Optional sensitivity run only. Never take more than one accepted step.
      call excess_gradient(nx,nz,area,y,test_q,work)
      if(test_q<=q) return
      coef=coef*0.5_dp
    end do
    y=x; coef=0; limited=0
  end subroutine
end module
