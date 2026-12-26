! Square MAC mesh. (i,j) is a zero-based cell index, not a vertex index.
module mac_grid
   use iso_fortran_env, only: real64
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   integer, parameter, public :: dp = real64
   public :: mac_field, init_grid, set_walls, divergence, project, pressure_matrix

   type :: mac_field
      integer :: n
      real(dp) :: h
      ! Tangential ghost values at j=-1,n for u and i=-1,n for v.
      real(dp), allocatable :: u(:,:), v(:,:)
   end type
contains
   subroutine init_grid(g,n,h)
      type(mac_field), intent(out) :: g
      integer, intent(in) :: n
      real(dp), intent(in) :: h
      if (n < 2 .or. h <= 0) error stop 'Invalid MAC mesh'
      g%n=n
      g%h=h
      allocate(g%u(0:n,-1:n),g%v(-1:n,0:n))
      g%u=0
      g%v=0
   end subroutine

   subroutine set_walls(g)
      type(mac_field), intent(inout) :: g
      integer :: n
      n=g%n
      ! Zero normal flow on the physical faces.
      g%u(0,:)=0
      g%u(n,:)=0
      g%v(:,0)=0
      g%v(:,n)=0
      ! Free slip: even reflection of tangential velocity.
      g%u(:,-1)=g%u(:,0)
      g%u(:,n)=g%u(:,n-1)
      g%v(-1,:)=g%v(0,:)
      g%v(n,:)=g%v(n-1,:)
   end subroutine

   subroutine divergence(g,div)
      type(mac_field), intent(in) :: g
      real(dp), intent(out) :: div(0:,0:)
      integer :: i,j
      do j=0,g%n-1
         do i=0,g%n-1
            div(i,j)=(g%u(i+1,j)-g%u(i,j)+g%v(i,j+1)-g%v(i,j))/g%h
         end do
      end do
   end subroutine

   ! A = -h**2 * Laplacian, homogeneous Neumann walls.
   ! Each interior face contributes a difference to its two adjacent cells.
   ! No exterior faces: the diagonal is 4, 3 or 2 automatically.
   subroutine pressure_matrix(p,ap)
      real(dp), intent(in) :: p(0:,0:)
      real(dp), intent(out) :: ap(0:,0:)
      integer :: i,j,n
      real(dp) :: jump
      n=size(p,1)
      ap=0
      do j=0,n-1
         do i=1,n-1
            jump=p(i,j)-p(i-1,j)
            ap(i,j)=ap(i,j)+jump
            ap(i-1,j)=ap(i-1,j)-jump
         end do
      end do
      do j=1,n-1
         do i=0,n-1
            jump=p(i,j)-p(i,j-1)
            ap(i,j)=ap(i,j)+jump
            ap(i,j-1)=ap(i,j-1)-jump
         end do
      end do
   end subroutine

   ! Solve at unit density with CG on the mean-free subspace.
   ! tol is an absolute tolerance for the *velocity divergence*, not pressure.
   subroutine project(g,dt,tol,p,it,div_before,div_after)
      type(mac_field), intent(inout) :: g
      real(dp), intent(in) :: dt,tol
      real(dp), intent(out) :: p(0:,0:),div_before,div_after
      integer, intent(out) :: it
      real(dp) :: r(0:g%n-1,0:g%n-1),d(0:g%n-1,0:g%n-1),ad(0:g%n-1,0:g%n-1)
      real(dp) :: rr,rr_new,denom,alpha,mean_div,scale
      integer :: n
      n=g%n
      if (dt<=0 .or. tol<=0 .or. any(shape(p)/=n)) error stop 'Invalid projection arguments'
      call set_walls(g)
      call divergence(g,r)
      div_before=maxval(abs(r))
      mean_div=sum(r)/size(r)
      if (.not.ieee_is_finite(mean_div)) error stop 'Non-finite tentative velocity'
      if (abs(mean_div)>128*epsilon(1._dp)*max(1._dp,div_before)) error stop 'Net boundary flux'

      ! b = -h^2 div(u*) / dt. The new divergence equals -(b-Ap) / scale.
      scale=g%h**2/dt
      r=-scale*(r-mean_div)
      p=0
      d=r
      rr=sum(r*r)
      it=0
      do while (maxval(abs(r))>0.5_dp*tol*scale)
         if (it>=n*n) error stop 'Pressure CG did not converge'
         call pressure_matrix(d,ad)
         denom=sum(d*ad)
         if (denom<=0) error stop 'Pressure CG breakdown'
         alpha=rr/denom
         p=p+alpha*d
         r=r-alpha*ad
         r=r-sum(r)/size(r)
         rr_new=sum(r*r)
         d=r+(rr_new/rr)*d
         rr=rr_new
         it=it+1
      end do
      p=p-sum(p)/size(p)

      ! The gradient must be the one paired with the divergence above.
      g%u(1:n-1,0:n-1)=g%u(1:n-1,0:n-1)-(dt/g%h)*(p(1:n-1,:)-p(0:n-2,:))
      g%v(0:n-1,1:n-1)=g%v(0:n-1,1:n-1)-(dt/g%h)*(p(:,1:n-1)-p(:,0:n-2))
      call set_walls(g)
      call divergence(g,r)
      div_after=maxval(abs(r))
      if (.not.all(ieee_is_finite(r)) .or. div_after>tol) error stop 'Divergence check failed'
   end subroutine
end module
