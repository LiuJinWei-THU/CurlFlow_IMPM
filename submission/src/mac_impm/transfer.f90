! Staggered material-point predictor. The two velocity lattices are offset
! by half a cell. Each carries its own directional mass, not half a mass.
module impm_transfer
   use mac_grid, only: dp
   use field_sampling, only: quadratic
   use disk_grid, only: disk_field
   use disk_direct, only: direct_samples,prepare_direct
   use tunnel_flow, only: project_tunnel
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: stencil,make_stencil,gather,scatter,stress_force,predict_project,initial_velocity
   public :: pic,rho,quadratic_velocity
   real(dp), parameter :: pic=0.03_dp,rho=1._dp
   type stencil
      integer :: i(-1:1),j(-1:1)
      real(dp) :: x(-1:1),z(-1:1),dx(-1:1),dz(-1:1)
   end type
contains
   ! Feng et al. (A3). Fold exterior weights onto the nearest edge,
   ! conserving the partition of unity and sum of derivatives.
   pure subroutine make_stencil(q,h,imax,jmax,s)
      real(dp), intent(in) :: q(2),h
      integer, intent(in) :: imax,jmax
      type(stencil), intent(out) :: s
      integer :: a(2)
      a=nint(q)
      s%i=max(0,min(imax,a(1)+[-1,0,1]))
      s%j=max(0,min(jmax,a(2)+[-1,0,1]))
      call quadratic(q(1)-a(1),s%x,s%dx)
      call quadratic(q(2)-a(2),s%z,s%dz)
      s%dx=s%dx/h
      s%dz=s%dz/h
   end subroutine

   pure subroutine pair(g,x,s,t)
      type(disk_field), intent(in) :: g
      real(dp), intent(in) :: x(2)
      type(stencil), intent(out) :: s,t
      call make_stencil(x/g%h-[0._dp,0.5_dp],g%h,g%nx,g%ny-1,s)
      call make_stencil(x/g%h-[0.5_dp,0._dp],g%h,g%nx-1,g%ny,t)
   end subroutine

   pure subroutine scatter(s,m,v,mass,mom)
      type(stencil), intent(in) :: s
      real(dp), intent(in) :: m,v
      real(dp), intent(inout) :: mass(0:,0:),mom(0:,0:)
      real(dp) :: w
      integer :: a,b,i,j
      do b=-1,1
         j=s%j(b)
         do a=-1,1
            i=s%i(a)
            w=m*s%x(a)*s%z(b)
            mass(i,j)=mass(i,j)+w
            mom(i,j)=mom(i,j)+v*w
         end do
      end do
   end subroutine

   pure function gather(s,f) result(v)
      type(stencil), intent(in) :: s
      real(dp), intent(in) :: f(0:,0:)
      real(dp) :: v
      integer :: a,b
      v=0
      do b=-1,1
         do a=-1,1
            v=v+s%x(a)*s%z(b)*f(s%i(a),s%j(b))
         end do
      end do
   end function

   pure function gradient(s,f) result(d)
      type(stencil), intent(in) :: s
      real(dp), intent(in) :: f(0:,0:)
      real(dp) :: d(2)
      integer :: a,b
      d=0
      do b=-1,1
         do a=-1,1
            d=d+f(s%i(a),s%j(b))*[s%dx(a)*s%z(b),s%x(a)*s%dz(b)]
         end do
      end do
   end function

   pure subroutine weak_force(s,stress,vol,f)
      type(stencil), intent(in) :: s
      real(dp), intent(in) :: stress(2),vol
      real(dp), intent(inout) :: f(0:,0:)
      integer :: i,j,a,b
      do b=-1,1
         j=s%j(b)
         do a=-1,1
            i=s%i(a)
            f(i,j)=f(i,j)-vol*(stress(1)*s%dx(a)*s%z(b)+stress(2)*s%x(a)*s%dz(b))
         end do
      end do
   end subroutine

   ! Eqs. (12)-(15). Newtonian stress has no history. Return dissipation
   ! for the independent work identity sum(v*f) = -sum(V*tau:grad v).
   pure subroutine stress_force(s,t,u,w,mu,vol,fx,fz,power)
      type(stencil), intent(in) :: s,t
      real(dp), intent(in) :: u(0:,0:),w(0:,0:),mu,vol
      real(dp), intent(inout) :: fx(0:,0:),fz(0:,0:)
      real(dp), intent(out) :: power
      real(dp) :: du(2),dw(2),tau(3)
      du=gradient(s,u)
      dw=gradient(t,w)
      tau=mu*[2*du(1),du(2)+dw(1),2*dw(2)]
      call weak_force(s,tau(1:2),vol,fx)
      call weak_force(t,tau(2:3),vol,fz)
      power=vol*(dot_product(tau(1:2),du)+dot_product(tau(2:3),dw))
   end subroutine

   pure function read_pair(s,t,field) result(v)
      type(stencil), intent(in) :: s,t
      type(direct_samples), intent(in) :: field
      real(dp) :: v(2)
      v=[gather(s,field%u(:,0:)),gather(t,field%v(0:,:))]
   end function

   pure function initial_velocity(g,field,x) result(v)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(in) :: field
      real(dp), intent(in) :: x(2)
      real(dp) :: v(2)
      type(stencil) :: s,t
      call pair(g,x,s,t)
      v=read_pair(s,t,field)
   end function

   ! Method D: centered quadratic B-splines of the two MAC components.
   ! pair folds the tangential ghosts consistently with prepare_direct.
   ! Replace each folded *normal* ghost by its odd reflection about
   ! the prescribed value, so the reconstructed trace still has u=U,
   ! w=0 at the respective channel ends and horizontal walls.
   pure function quadratic_velocity(g,field,x) result(v)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(in) :: field
      real(dp), intent(in) :: x(2)
      real(dp) :: v(2)
      type(stencil) :: s,t
      integer :: i,j
      call pair(g,x,s,t)
      v=read_pair(s,t,field)
      i=s%i(0)
      j=t%j(0)
      if (i==0) then
         v(1)=v(1)+s%x(-1)*dot_product(s%z,field%u(0,s%j)-field%u(1,s%j))
      else if (i==g%nx) then
         v(1)=v(1)+s%x(1)*dot_product(s%z,field%u(i,s%j)-field%u(i-1,s%j))
      end if
      if (j==0) then
         v(2)=v(2)+t%z(-1)*dot_product(t%x,field%v(t%i,0)-field%v(t%i,1))
      else if (j==g%ny) then
         v(2)=v(2)+t%z(1)*dot_product(t%x,field%v(t%i,j)-field%v(t%i,j-1))
      end if
   end function

   subroutine predict_project(g,field,x,vel,dt,nu,volume,power,missing,probe)
      type(disk_field), intent(inout) :: g
      type(direct_samples), intent(inout) :: field
      real(dp), intent(in) :: x(:,:),dt,nu,volume
      real(dp), intent(inout) :: vel(:,:)
      real(dp), intent(out) :: power
      integer, intent(out) :: missing
      integer, intent(in) :: probe
      type(direct_samples) :: before
      type(stencil), allocatable :: s(:),t(:)
      real(dp), allocatable :: mx(:,:),mz(:,:),fx(:,:),fz(:,:)
      real(dp) :: mass,eps,d,v0(2),v1(2)
      integer :: k,n,nx,ny
      nx=g%nx
      ny=g%ny
      n=size(x,2)
      mass=rho*volume
      eps=mass*1.e-10_dp
      allocate(s(n),t(n),mx(0:nx,0:ny-1),mz(0:nx-1,0:ny),fx(0:nx,0:ny-1),fz(0:nx-1,0:ny))
      mx=0
      mz=0
      g%u=0
      g%v=0
      do k=1,n
         call pair(g,x(:,k),s(k),t(k))
         call scatter(s(k),mass,vel(1,k),mx,g%u)
         call scatter(t(k),mass,vel(2,k),mz,g%v)
      end do
      if (max(abs(sum(mx)-n*mass),abs(sum(mz)-n*mass))>1.e-11_dp*n*mass) error stop 'P2G mass'
      ! A poorly sampled open face keeps the last projected velocity.
      ! Covered faces use a tangential extension, never their raw scatter.
      missing=count(g%au>0.and.mx<=eps)+count(g%av>0.and.mz<=eps)
      where (mx>eps)
         g%u=g%u/max(eps,mx)
      elsewhere
         g%u=field%u(:,0:ny-1)
      end where
      where (mz>eps)
         g%v=g%v/max(eps,mz)
      elsewhere
         g%v=field%v(0:nx-1,:)
      end where
      call prepare_direct(g,before)
      ! Retain raw P2G for the FLIP delta. The viscous gradient sees
      ! prescribed outer face values and the slip extension at the disk.
      g%u(0,:)=g%speed
      g%u(nx,:)=g%speed
      g%v(:,0)=0
      g%v(:,ny)=0
      call prepare_direct(g,field)
      fx=0
      fz=0
      power=0
      do k=1,n
         call stress_force(s(k),t(k),field%u(:,0:),field%v(0:,:),rho*nu,volume,fx,fz,d)
         power=power+d
      end do
      ! Optional read-only trace before the explicit viscous increment.
      ! Record the masses and forces themselves, not a second evaluation.
      if (probe/=0) write(probe) mx,mz,fx,fz,g%u,g%v
      where (mx>eps.and.g%au>0) g%u=g%u+dt*fx/max(mx,eps)
      where (mz>eps.and.g%av>0) g%v=g%v+dt*fz/max(mz,eps)
      where (g%au<=0) g%u=0
      where (g%av<=0) g%v=0
      call project_tunnel(g,1.e-11_dp)
      call prepare_direct(g,field)
      do k=1,n
         v0=read_pair(s(k),t(k),before)
         v1=read_pair(s(k),t(k),field)
         vel(:,k)=v1+(1-pic)*(vel(:,k)-v0)
      end do
      if (.not.all(ieee_is_finite(vel))) error stop 'Invalid G2P velocity'
   end subroutine
end module
