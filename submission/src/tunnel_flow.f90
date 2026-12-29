! Figure 19. The Euler mesh evolves; only the obstacles are fixed.
module tunnel_flow
   use ieee_arithmetic, only: ieee_is_finite
   use mac_grid, only: dp
   use disk_grid, only: disk_field,init_geometry,disk_divergence
   use disk_direct, only: direct_samples,sample_direct
   use disk_trace, only: first_contact
   implicit none
   private
   public :: init_tunnel,step_tunnel,advect_tunnel,project_tunnel
contains
   subroutine init_tunnel(g,nx,ny,h,center,radius,speed,tol,jagged)
      type(disk_field), intent(out) :: g
      integer, intent(in) :: nx,ny
      real(dp), intent(in) :: h,center(2),radius,speed,tol
      logical, intent(in), optional :: jagged
      call init_geometry(g,nx,ny,h,center,radius,speed,tol,jagged)
      g%horizontal=.true.
      g%u=merge(speed,0._dp,g%au>0)
      g%v=0
      call factor_pressure(g)
      call project_tunnel(g,tol)
   end subroutine

   ! Order the unknowns along y first. Each pressure row fits in a band of
   ! half-width ny, even when solid cells are omitted. Pin p(0,0) to zero.
   subroutine factor_pressure(g)
      type(disk_field), intent(inout) :: g
      integer :: nx,ny,i,j,k,m,n,l,neighbor,ierr
      real(dp) :: diag
      nx=g%nx
      ny=g%ny
      allocate(g%pressure_id(0:nx-1,0:ny-1))
      g%pressure_id=0
      n=0
      do i=0,nx-1
         do j=0,ny-1
            if (i==0.and.j==0) cycle
            if (g%au(i,j)+g%au(i+1,j)+g%av(i,j)+g%av(i,j+1)<=0) cycle
            n=n+1
            g%pressure_id(i,j)=n
         end do
      end do
      allocate(g%factor(0:ny,n),stat=ierr)
      if (ierr/=0) error stop 'Cannot allocate tunnel pressure band'
      ! Store the lower triangle, A(k+l,k) at (l,k). A prescribed face
      ! contributes to the flux balance but not to a pressure difference.
      associate(a=>g%factor)
         a=0
         do i=0,nx-1
            do j=0,ny-1
               k=g%pressure_id(i,j)
               if (k==0) cycle
               diag=0
               if (i>0) diag=diag+g%au(i,j)
               if (j>0) diag=diag+g%av(i,j)
               if (i<nx-1.and.g%au(i+1,j)>0) then
                  diag=diag+g%au(i+1,j)
                  neighbor=g%pressure_id(i+1,j)
                  a(neighbor-k,k)=-g%au(i+1,j)
               end if
               if (j<ny-1.and.g%av(i,j+1)>0) then
                  diag=diag+g%av(i,j+1)
                  neighbor=g%pressure_id(i,j+1)
                  a(neighbor-k,k)=-g%av(i,j+1)
               end if
               a(0,k)=diag
            end do
         end do
         ! Banded Cholesky A = L L^T, computed once per fixed geometry.
         do k=1,n
            if (a(0,k)<=0.or..not.ieee_is_finite(a(0,k))) error stop 'Singular tunnel pressure operator'
            a(0,k)=sqrt(a(0,k))
            m=min(n-k,ny)
            a(1:m,k)=a(1:m,k)/a(0,k)
            do l=1,m
               a(0:m-l,k+l)=a(0:m-l,k+l)-a(l,k)*a(l:m,k)
            end do
         end do
      end associate
   end subroutine

   subroutine solve_pressure(factor,x)
      real(dp), intent(in) :: factor(0:,:)
      real(dp), intent(inout) :: x(:)
      integer :: n,k,m
      n=size(x)
      do k=1,n
         m=min(n-k,ubound(factor,1))
         x(k)=x(k)/factor(0,k)
         x(k+1:k+m)=x(k+1:k+m)-factor(1:m,k)*x(k)
      end do
      do k=n,1,-1
         m=min(n-k,ubound(factor,1))
         x(k)=(x(k)-dot_product(factor(1:m,k),x(k+1:k+m)))/factor(0,k)
      end do
   end subroutine

   subroutine project_tunnel(g,tol)
      type(disk_field), intent(inout) :: g
      real(dp), intent(in) :: tol
      integer :: nx,ny,i,j,k
      real(dp), allocatable :: rhs(:,:),p(:)
      nx=g%nx
      ny=g%ny
      g%u(0,:)=g%speed
      g%u(nx,:)=g%speed
      g%v(:,0)=0
      g%v(:,ny)=0
      allocate(rhs(0:nx-1,0:ny-1),p(0:size(g%factor,2)))
      call disk_divergence(g,rhs)
      g%div_before=maxval(abs(rhs))
      g%div_after=g%div_before
      g%iterations=0
      ! The unknown is dt*p/(rho*h), so each difference is a velocity.
      ! Recheck the actual flux residual, including the pinned cell. If
      ! roundoff accumulates there, refine the same projection with L.
      do while (g%div_after>tol)
         if (g%iterations>=3) error stop 'Tunnel projection residual exceeds tolerance'
         p(0)=0
         do i=0,nx-1
            do j=0,ny-1
               k=g%pressure_id(i,j)
               if (k>0) p(k)=-g%h*rhs(i,j)
            end do
         end do
         call solve_pressure(g%factor,p(1:))
         do j=0,ny-1
            do i=1,nx-1
               if (g%au(i,j)>0) g%u(i,j)=g%u(i,j)-(p(g%pressure_id(i,j))-p(g%pressure_id(i-1,j)))
            end do
         end do
         do j=1,ny-1
            do i=0,nx-1
               if (g%av(i,j)>0) g%v(i,j)=g%v(i,j)-(p(g%pressure_id(i,j))-p(g%pressure_id(i,j-1)))
            end do
         end do
         call disk_divergence(g,rhs)
         g%div_after=maxval(abs(rhs))
         g%iterations=g%iterations+1
      end do
      if (.not.all(ieee_is_finite(rhs))) error stop 'Nonfinite tunnel divergence'
   end subroutine

   subroutine step_tunnel(g,b,dt,tol)
      type(disk_field), intent(inout) :: g
      type(direct_samples), intent(in) :: b
      real(dp), intent(in) :: dt,tol
      if (.not.g%horizontal.or..not.allocated(g%factor)) error stop 'Tunnel has not been initialized'
      if (min(dt,tol)<=0.or..not.all(ieee_is_finite([dt,tol]))) error stop 'Invalid tunnel step'
      call advect_tunnel(g,b,dt)
      call project_tunnel(g,tol)
   end subroutine

   ! FLIP requests only the unsupported faces. Passive advection updates all.
   subroutine advect_tunnel(g,b,dt,missing_u,missing_v)
      type(disk_field), intent(inout) :: g
      type(direct_samples), intent(in) :: b
      real(dp), intent(in) :: dt
      logical, intent(in), optional :: missing_u(0:,0:),missing_v(0:,0:)
      real(dp) :: x(2),q(2),v(2)
      integer :: i,j
      ! b contains the entire old velocity, including its slip extension.
      ! A partially open face can have its nominal MAC centre in a solid.
      ! Start that characteristic at the open midpoint q, then transfer the
      ! displacement to the regular lattice so zero dt reproduces b exactly.
      do j=0,g%ny-1
         do i=1,g%nx-1
            if (g%au(i,j)<=0) cycle
            if (present(missing_u)) then
               if (.not.missing_u(i,j)) cycle
            end if
            x=g%h*[real(i,dp),j+0.5_dp]
            q=x
            if (g%au(i,j)<0.5_dp) q(2)=x(2)+sign(0.5_dp*g%h*(1-g%au(i,j)),g%phi(i,j+1))
            call advected(g,b,x,q,dt,v)
            g%u(i,j)=v(1)
         end do
      end do
      do j=1,g%ny-1
         do i=0,g%nx-1
            if (g%av(i,j)<=0) cycle
            if (present(missing_v)) then
               if (.not.missing_v(i,j)) cycle
            end if
            x=g%h*[i+0.5_dp,real(j,dp)]
            q=x
            if (g%av(i,j)<0.5_dp) q(1)=x(1)+sign(0.5_dp*g%h*(1-g%av(i,j)),g%phi(i+1,j))
            call advected(g,b,x,q,dt,v)
            g%v(i,j)=v(2)
         end do
      end do
   end subroutine

   ! Kutta RK3 backtrace. Clip every stage from q at its first crossing of
   ! the fixed polygon, even when the proposed endpoint is back in the fluid.
   pure subroutine advected(g,b,x,q,dt,v)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(in) :: b
      real(dp), intent(in) :: x(2),q(2),dt
      real(dp), intent(out) :: v(2)
      real(dp) :: k1(2),k2(2),k3(2)
      k1=sample_direct(g,b,q)
      k2=at_departure(-0.5_dp*dt*k1,q)
      k3=at_departure(-0.75_dp*dt*k2,q)
      v=at_departure(-dt*(2*k1+3*k2+4*k3)/9,x)
   contains
      pure function at_departure(delta,origin) result(vel)
         real(dp), intent(in) :: delta(2),origin(2)
         real(dp) :: vel(2),alpha,pos(2)
         logical :: hit
         call first_contact(g,q,q+delta,hit,alpha)
         pos=origin+alpha*delta
         if (pos(1)<0) then
            vel=[g%speed,0._dp]
         else
            pos=max(0._dp,min(g%h*[g%nx,g%ny],pos))
            vel=sample_direct(g,b,pos)
         end if
      end function
   end subroutine
end module
