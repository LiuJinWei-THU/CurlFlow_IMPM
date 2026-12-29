! Planar transport only. The IMPM forces, pressure and PIC/FLIP update stay in
! MPM3D. Coordinates passed to this module are in cells, coeff = psi / h (m/s).
module dam_curl
  use iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: stream_grid, recover, sample, basis, extrapolate, fit_interface
  type stream_grid
    integer :: nx, nz
    real(dp), allocatable :: c(:,:)  ! one reflected control layer for solid walls
    integer, allocatable :: level(:,:)
    real(dp) :: fit_error=0, residual=0, normal_in=0, normal_out=0
    integer :: iters=0, nquad=0, nlinear=0, none=0, nseg=0
  end type
contains
  pure subroutine basis(s,b,d)
    real(dp),intent(in) :: s
    real(dp),intent(out) :: b(-1:1),d(-1:1)
    b=[0.5_dp*(0.5_dp-s)**2,0.75_dp-s*s,0.5_dp*(0.5_dp+s)**2]
    d=[s-0.5_dp,-2*s,0.5_dp+s]
  end subroutine

  function sample(g,x,z) result(v)
    type(stream_grid),intent(in) :: g
    real(dp),intent(in) :: x,z
    real(dp) :: v(2),bx(-1:1),bz(-1:1),dx(-1:1),dz(-1:1),p
    integer :: i,j,a,b
    i=nint(x); j=nint(z)
    if(i<0.or.i>g%nx.or.j<0.or.j>g%nz) error stop 'dam: RK sample outside tank'
    call basis(x-i,bx,dx)
    call basis(z-j,bz,dz)
    v=0
    do b=-1,1
      do a=-1,1
        if(g%level(i+a,j+b)<0) error stop 'dam: missing air control value in RK stencil'
        p=g%c(i+a,j+b)-g%c(i,j)
        v(1)=v(1)+bx(a)*dz(b)*p
        v(2)=v(2)-dx(a)*bz(b)*p
      end do
    end do
  end function

  subroutine recover(g,v,wet,quadratic)
    ! The final nodal velocities need not have exactly closed edge fluxes.
    ! Minimize sum_edges (c_b-c_a-q_ab)^2 on the wet graph, q=+u or -w.
    ! Finite-volume closure then telescopes. This fit never changes momentum.
    type(stream_grid),intent(inout) :: g
    real(dp),intent(in) :: v(:,0:,0:)
    logical,intent(in) :: wet(:,:),quadratic
    integer :: nx,nz,n,s,i,j,k,l,a,b,top,head,m,nfree,iter,idx,root,jj
    integer,allocatable :: adj(:,:),deg(:),free(:),queue(:)
    integer,allocatable :: id(:,:)
    integer :: nb
    logical,allocatable :: lock(:),visited(:)
    real(dp),allocatable :: c(:),rhs(:),r(:),p(:),inv(:),ap(:),z(:)
    real(dp) :: normq,tol,rz,rz2,alpha,beta,denom,fit,qr
    logical :: anchored
    nx=size(wet,1); nz=size(wet,2); s=nx+1; n=s*(nz+1)
    if(.not.allocated(g%c)) then
      g%nx=nx; g%nz=nz
      allocate(g%c(-1:nx+1,-1:nz+1),g%level(-1:nx+1,-1:nz+1))
      g%c=0
    end if
    if(g%nx/=nx.or.g%nz/=nz) error stop 'dam: grid size changed'
    allocate(adj(4,n),deg(n),free(n),queue(n),visited(n),lock(n),c(0:n),rhs(n),inv(n))
    adj=0; deg=0; rhs=0; lock=.false.; c=0; normq=0
    g%level=-1
    do j=0,nz
      do i=0,nx
        a=1+i+j*s
        lock(a)=i==0.or.i==nx.or.j==0.or.j==nz
        if(.not.lock(a)) c(a)=g%c(i,j)
        if(i<nx) then
          if(wet(i+1,max(1,j)).or.wet(i+1,min(nz,j+1))) &
            call add_edge(a,a+1,-0.5_dp*(v(2,i,j)+v(2,i+1,j)))
        end if
        if(j<nz) then
          if(wet(max(1,i),j+1).or.wet(min(nx,i+1),j+1)) &
            call add_edge(a,a+s,0.5_dp*(v(1,i,j)+v(1,i,j+1)))
        end if
      end do
    end do
    ! A detached component needs its own gauge. Keep one previous coefficient.
    allocate(id(0:nx,0:nz))
    id=0; nb=0; visited=.false.
    do root=1,n
      if(deg(root)==0.or.visited(root)) cycle
      top=1; head=1; queue(1)=root; visited(root)=.true.; anchored=.false.
      do while(head<=top)
        a=queue(head); head=head+1
        if(lock(a)) anchored=.true.
        do l=1,deg(a)
          b=adj(l,a)
          if(visited(b)) cycle
          top=top+1; queue(top)=b; visited(b)=.true.
        end do
      end do
      if(.not.anchored) then
        nb=nb+1; lock(root)=.true.; c(root)=0
        do l=1,top
          id(mod(queue(l)-1,s),(queue(l)-1)/s)=nb
        end do
      end if
    end do
    nfree=0
    do k=1,n
      if(deg(k)==0.or.lock(k)) cycle
      nfree=nfree+1
      free(nfree)=k
      inv(nfree)=1.0_dp/deg(k)
    end do
    m=nfree
    allocate(r(m),ap(m),p(0:n),z(m))
    p=0
    call apply(c,ap)
    r=rhs(free(:m))-ap
    z=inv(:m)*r
    p(free(:m))=z
    rz=dot_product(z,r)
    tol=1.e-11_dp*max(1.0_dp,sqrt(normq))
    iter=0
    do while(dot_product(r,r)>tol*tol)
      iter=iter+1
      if(iter>max(600,8*(nx+nz))) error stop 'dam: edge fit did not converge'
      call apply(p,ap)
      denom=0
      do k=1,m
        denom=denom+p(free(k))*ap(k)
      end do
      if(denom<=0) error stop 'dam: invalid edge fit'
      alpha=rz/denom
      do k=1,m
        idx=free(k)
        c(idx)=c(idx)+alpha*p(idx)
      end do
      r=r-alpha*ap
      z=inv(:m)*r
      rz2=dot_product(z,r)
      beta=rz2/rz
      do k=1,m
        idx=free(k)
        p(idx)=z(k)+beta*p(idx)
      end do
      rz=rz2
    end do
    call apply(c,ap)
    g%residual=norm2(rhs(free(:m))-ap)/max(1.0_dp,sqrt(normq))
    if(.not.(g%residual<1.e-8_dp)) error stop 'dam: excessive edge fit residual'
    g%iters=iter
    fit=0
    do a=1,n
      if(deg(a)==0) cycle
      i=mod(a-1,s); jj=(a-1)/s
      g%c(i,jj)=c(a); g%level(i,jj)=0
      do k=1,deg(a)
        b=adj(k,a)
        if(b<=a) cycle
        if(b==a+1) then
          qr=-0.5_dp*(v(2,i,jj)+v(2,i+1,jj))
        else
          qr=0.5_dp*(v(1,i,jj)+v(1,i,jj+1))
        end if
        fit=fit+(c(b)-c(a)-qr)**2
      end do
    end do
    g%fit_error=sqrt(fit/max(normq,1.e-30_dp))
    g%normal_in=0; g%normal_out=0; g%nseg=0
    if(nb>0) call align_gauges(g,v,id,nb)
    call extrapolate(g,v,quadratic)
  contains
    subroutine add_edge(ia,ib,q)
      integer,intent(in) :: ia,ib
      real(dp),intent(in) :: q
      deg(ia)=deg(ia)+1; adj(deg(ia),ia)=ib
      deg(ib)=deg(ib)+1; adj(deg(ib),ib)=ia
      rhs(ia)=rhs(ia)-q; rhs(ib)=rhs(ib)+q
      normq=normq+q*q
    end subroutine
    subroutine apply(field,y)
      real(dp),intent(in) :: field(0:)
      real(dp),intent(out) :: y(:)
      integer :: t,id
      do t=1,m
        id=free(t)
        y(t)=deg(id)*field(id)-field(adj(1,id))-field(adj(2,id))-field(adj(3,id))-field(adj(4,id))
      end do
    end subroutine
  end subroutine

  subroutine align_gauges(g,v,id,nb)
    ! Disconnected sheets have independent constants. If a 3x3 patch can
    ! cover both, fit their offsets before sharing any air coefficients.
    ! Shifting a whole component does not change any of its edge fluxes.
    type(stream_grid),intent(inout) :: g
    real(dp),intent(in) :: v(:,0:,0:)
    integer,intent(in) :: id(0:,0:),nb
    integer :: a,b,i,j,k,l,u,w,n
    real(dp),allocatable :: h(:,:),rhs(:),shift(:),p(:),r(:),ap(:)
    real(dp) :: weight,target,ds,rr,rr2,step,tol
    allocate(h(0:nb,0:nb),rhs(0:nb),shift(0:nb),p(nb),r(nb),ap(nb))
    h=0; rhs=0; shift=0
    do j=0,g%nz
      do i=0,g%nx
        a=id(i,j)
        if(a==0) cycle
        do l=max(0,j-2),min(g%nz,j+2)
          do k=max(0,i-2),min(g%nx,i+2)
            b=id(k,l)
            if(a<=b) cycle
            u=k-i; w=l-j
            if(g%level(k,l)==0) then
              ds=.5_dp*((v(1,i,j)+v(1,k,l))*w-(v(2,i,j)+v(2,k,l))*u)
              target=g%c(k,l)-g%c(i,j)-ds
            else if(k==0.or.k==g%nx.or.l==0.or.l==g%nz) then
              if((k/=i.and.l/=j)) cycle
              target=-g%c(i,j)-(v(1,i,j)*w-v(2,i,j)*u)
            else
              cycle
            end if
            weight=1._dp/(u*u+w*w)
            h(a,a)=h(a,a)+weight; h(b,b)=h(b,b)+weight
            h(a,b)=h(a,b)-weight; h(b,a)=h(b,a)-weight
            rhs(a)=rhs(a)+weight*target; rhs(b)=rhs(b)-weight*target
          end do
        end do
      end do
    end do
    ! Zero-start CG picks a compatible offset even for an unanchored cluster.
    p=rhs(1:); r=p; rr=dot_product(p,p); tol=max(1.e-24_dp,rr*1.e-22_dp)
    do n=1,4*nb+10
      if(rr<=tol) exit
      ap=matmul(h(1:,1:),p)
      if(dot_product(p,ap)<=0) exit
      step=rr/dot_product(p,ap)
      shift(1:)=shift(1:)+step*p
      r=r-step*ap; rr2=dot_product(r,r)
      p=r+(rr2/rr)*p; rr=rr2
    end do
    if(.not.(rr<=100*tol)) error stop 'dam: incompatible droplet offsets'
    do j=0,g%nz
      do i=0,g%nx
        g%c(i,j)=g%c(i,j)+shift(id(i,j))
      end do
    end do
  end subroutine

  subroutine reflect(g)
    type(stream_grid),intent(inout) :: g
    integer :: nx,nz
    nx=g%nx; nz=g%nz
    g%c(0,:)=0; g%c(nx,:)=0; g%c(:,0)=0; g%c(:,nz)=0
    g%c(-1,:)=-g%c(1,:); g%c(nx+1,:)=-g%c(nx-1,:)
    g%c(:,-1)=-g%c(:,1); g%c(:,nz+1)=-g%c(:,nz-1)
    g%level(-1,:)=g%level(1,:); g%level(nx+1,:)=g%level(nx-1,:)
    g%level(:,-1)=g%level(:,1); g%level(:,nz+1)=g%level(:,nz-1)
  end subroutine

  subroutine extrapolate(g,v,quadratic)
    ! Fill two Chebyshev layers synchronously. Search inward along axes first.
    ! A dry node gets one coefficient shared by every particle and RK stage.
    type(stream_grid),intent(inout) :: g
    real(dp),intent(in) :: v(:,0:,0:)
    logical,intent(in) :: quadratic
    integer,parameter :: di(8)=[-1,1,0,0,-1,-1,1,1], dj(8)=[0,0,-1,1,-1,1,-1,1]
    integer :: i,j,d,k,a,b,l,ii(3),jj(3),num,nt,nx,nz
    real(dp) :: s,backup,p0,q,r,ds,ds2,w
    nx=g%nx; nz=g%nz
    g%nquad=0; g%nlinear=0; g%none=0
    do l=1,2
      do j=0,nz
        do i=0,nx
          if(g%level(i,j)>=0) cycle
          if(.not.any(g%level(i-1:i+1,j-1:j+1)==l-1)) cycle
          g%level(i,j)=l
          if(i==0.or.i==nx.or.j==0.or.j==nz) then
            g%c(i,j)=0
            cycle
          end if
          num=0; nt=0; backup=0; s=0
          do d=1,8
            if(d==5.and.num>0) exit
            do k=1,3
              ii(k)=i+k*di(d); jj(k)=j+k*dj(d)
            end do
            a=ii(1); b=jj(1)
            if(g%level(a,b)<0.or.g%level(a,b)>=l) cycle
            p0=g%c(a,b)
            backup=backup+p0+di(d)*v(2,a,b)-dj(d)*v(1,a,b)
            nt=nt+1
            if(.not.known(2)) cycle
            q=g%c(ii(2),jj(2)); ds=p0-q
            w=p0+ds
            if(quadratic.and.l==1.and.known(3)) then
              r=g%c(ii(3),jj(3)); ds2=q-r
              ! Limit the second difference at noisy interfaces or sharp turns.
              if(abs(ds-ds2)<=0.5_dp*max(abs(ds),abs(ds2))) then
                w=w+(ds-ds2)
                g%nquad=g%nquad+1
              else
                g%nlinear=g%nlinear+1
              end if
            else
              g%nlinear=g%nlinear+1
            end if
            s=s+w; num=num+1
          end do
          if(num>0) then
            g%c(i,j)=s/num
          else
            if(nt==0) error stop 'dam: empty one-sided stencil'
            g%c(i,j)=backup/nt; g%none=g%none+1
          end if
        end do
      end do
    end do
    call reflect(g)
  contains
    logical function known(at)
      integer,intent(in) :: at
      known=.false.
      if(ii(at)<0.or.ii(at)>nx.or.jj(at)<0.or.jj(at)>nz) return
      known=g%level(ii(at),jj(at))>=0.and.g%level(ii(at),jj(at))<l
    end function
  end subroutine

  subroutine fit_interface(g,v,phi,change)
    ! Each marching-squares segment lies in a single quadratic spline patch.
    ! C c is its mean normal speed, computed by an endpoint difference.
    ! Match the line integral of projected Q1 velocity using a regularized fit.
    type(stream_grid),intent(inout) :: g
    real(dp),intent(in) :: v(:,0:,0:),phi(:,:)
    logical,intent(in) :: change
    integer :: nx,nz,i,j,k,m,l,a,b,iter,q,ne
    real(dp) :: f(4),x(4),z(4),t,d2,rr,alpha,beta,r2,err
    real(dp),parameter :: xx(4)=[-.5_dp,.5_dp,.5_dp,-.5_dp],zz(4)=[-.5_dp,-.5_dp,.5_dp,.5_dp]
    real(dp),parameter :: penalty=8._dp
    real(dp),allocatable :: mat(:,:,:),res(:),r(:,:),p(:,:),ap(:,:),delta(:,:),reg(:,:)
    integer,allocatable :: ix(:),iz(:)
    nx=g%nx; nz=g%nz
    m=0; ne=2*nx*nz
    allocate(mat(-1:1,-1:1,ne),res(ne),ix(ne),iz(ne))
    do j=1,nz-1
      do i=1,nx-1
        f=[phi(i,j),phi(i+1,j),phi(i+1,j+1),phi(i,j+1)]
        if(minval(f)>=0.or.maxval(f)<0) cycle
        if(any(g%level(i-1:i+1,j-1:j+1)<0)) error stop 'dam: missing interface coefficients'
        l=0
        do a=1,4
          b=mod(a,4)+1
          if((f(a)<0).eqv.(f(b)<0)) cycle
          t=f(a)/(f(a)-f(b))
          l=l+1
          x(l)=xx(a)+t*(xx(b)-xx(a)); z(l)=zz(a)+t*(zz(b)-zz(a))
        end do
        if(l==2) then
          call segment(1,2)
        else if(l==4) then
          if((sum(f)<0).eqv.(f(1)<0)) then
            call segment(1,2); call segment(3,4)
          else
            call segment(1,4); call segment(2,3)
          end if
        end if
      end do
    end do
    g%nseg=m
    if(m==0) return
    g%normal_in=sqrt(sum(res(:m)**2)/m)
    g%normal_out=g%normal_in
    if(.not.change) return
    allocate(r(0:nx,0:nz),p(0:nx,0:nz),ap(0:nx,0:nz),delta(0:nx,0:nz),reg(0:nx,0:nz))
    ! Minimize ||W delta||^2 + penalty ||C delta - residual||^2.
    ! Moving wet controls costs 9x more. Wall coefficients stay fixed.
    reg=merge(9.0_dp,1.0_dp,g%level(0:nx,0:nz)==0)
    delta=0; r=0
    do q=1,m
      a=ix(q); b=iz(q)
      r(a-1:a+1,b-1:b+1)=r(a-1:a+1,b-1:b+1)+penalty*res(q)*mat(:,:,q)
    end do
    p=r; rr=sum(r*r)
    do iter=1,36
      if(rr<1.e-22_dp) exit
      ap=reg*p
      do q=1,m
        a=ix(q); b=iz(q)
        d2=penalty*sum(p(a-1:a+1,b-1:b+1)*mat(:,:,q))
        ap(a-1:a+1,b-1:b+1)=ap(a-1:a+1,b-1:b+1)+d2*mat(:,:,q)
      end do
      alpha=rr/sum(p*ap)
      delta=delta+alpha*p; r=r-alpha*ap
      r2=sum(r*r); beta=r2/rr; p=r+beta*p; rr=r2
    end do
    g%c(0:nx,0:nz)=g%c(0:nx,0:nz)+delta
    call reflect(g)
    err=0
    do q=1,m
      a=ix(q); b=iz(q)
      err=err+(res(q)-sum(delta(a-1:a+1,b-1:b+1)*mat(:,:,q)))**2
    end do
    g%normal_out=sqrt(err/m)
    if(g%normal_out>g%normal_in+1.e-10_dp) error stop 'dam: flux fit increased mismatch'
  contains
    subroutine segment(left,right)
      integer,intent(in) :: left,right
      integer :: id,u,w,ns,jj,jx,jz
      real(dp) :: ax(-1:1),az(-1:1),bx(-1:1),bz(-1:1),tmp(-1:1)
      real(dp) :: sx,sz,len,ts(4),a0,a1,xi,zi,tt,vel(2),target,rate
      sx=x(right)-x(left); sz=z(right)-z(left)
      len=sqrt(sx*sx+sz*sz)
      if(len<1.e-6_dp) return
      m=m+1; ix(m)=i; iz(m)=j
      call basis(x(left),ax,tmp); call basis(z(left),az,tmp)
      call basis(x(right),bx,tmp); call basis(z(right),bz,tmp)
      do w=-1,1
        do u=-1,1
          mat(u,w,m)=(bx(u)*bz(w)-ax(u)*az(w))/len
        end do
      end do
      ! Split at the nodal lines and use two Gauss points on each Q1 piece.
      ns=1; ts(1)=0
      if(x(left)*x(right)<0) then
        ns=ns+1; ts(ns)=-x(left)/sx
      end if
      if(z(left)*z(right)<0) then
        ns=ns+1; ts(ns)=-z(left)/sz
      end if
      if(ns==3) then
        if(ts(2)>ts(3)) ts(2:3)=ts(3:2:-1)
      end if
      ts(ns+1)=1; target=0
      do id=1,ns
        a0=ts(id); a1=ts(id+1)
        do jj=-1,1,2
          tt=(a0+a1+jj*(a1-a0)/sqrt(3._dp))/2
          xi=i+x(left)+tt*sx; zi=j+z(left)+tt*sz
          jx=floor(xi); jz=floor(zi)
          xi=xi-jx; zi=zi-jz
          vel=(1-zi)*((1-xi)*v(:,jx,jz)+xi*v(:,jx+1,jz)) + &
                      zi*((1-xi)*v(:,jx,jz+1)+xi*v(:,jx+1,jz+1))
          target=target+(a1-a0)*(sz*vel(1)-sx*vel(2))/(2*len)
        end do
      end do
      rate=sum(mat(:,:,m)*g%c(i-1:i+1,j-1:j+1))
      res(m)=target-rate
      if(i==1) mat(-1,:,m)=0
      if(i==nx-1) mat(1,:,m)=0
      if(j==1) mat(:,-1,m)=0
      if(j==nz-1) mat(:,1,m)=0
    end subroutine
  end subroutine
end module
