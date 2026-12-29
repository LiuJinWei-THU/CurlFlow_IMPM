! Figure 9(a,b): both particle policies read the same free-slip MAC extension.
module disk_direct
   use mac_grid, only: dp
   use disk_grid, only: disk_field,closest_wall
   implicit none
   private
   public :: direct_samples,prepare_direct,sample_direct

   type :: direct_samples
      real(dp), allocatable :: u(:,:),v(:,:)
   end type
contains
   ! q is measured in grid spacings from the first sample of f.
   ! Only the extension step masks missing faces. An open face already
   ! carries a velocity, not a flux, so its aperture is NOT a weight.
   pure subroutine interpolate(f,q,value,aperture,valid)
      real(dp), intent(in) :: f(0:,0:),q(2)
      real(dp), intent(out) :: value
      real(dp), intent(in), optional :: aperture(0:,0:)
      logical, intent(out), optional :: valid
      real(dp) :: p(2),a,b,w(0:1,0:1),total
      integer :: i,j

      p=max(0._dp,min(q,real(ubound(f),dp)))
      i=min(floor(p(1)),ubound(f,1)-1)
      j=min(floor(p(2)),ubound(f,2)-1)
      a=p(1)-i
      b=p(2)-j
      w(:,0)=(1-b)*[1-a,a]
      w(:,1)=b*[1-a,a]
      if (present(valid)) valid=.true.
      if (present(aperture)) then
         where (aperture(i:i+1,j:j+1)<=0) w=0
         total=sum(w)
         if (total<=epsilon(1._dp)) then
            if (present(valid)) valid=.false.
            value=0
            return
         end if
         w=w/total
      end if
      value=sum(w*f(i:i+1,j:j+1))
   end subroutine

   ! Evaluate both velocity components at one fluid point before removing
   ! the wall-normal part. Never use previously extended values as donors.
   function slip_velocity(g,x) result(v)
      type(disk_field), intent(in) :: g
      real(dp), intent(in) :: x(2)
      real(dp) :: v(2),cp(2),normal(2),jac(2,2),dist,q(2)
      logical :: have_u,have_v
      integer :: k
      call closest_wall(g,x,cp,normal,jac,dist)
      do k=1,2
         q=cp/g%h+(0.5_dp*k)*normal
         call interpolate(g%u,q-[0._dp,0.5_dp],v(1),g%au,have_u)
         call interpolate(g%v,q-[0.5_dp,0._dp],v(2),g%av,have_v)
         if (have_u.and.have_v) then
            v=v-dot_product(v,normal)*normal
            return
         end if
      end do
      error stop 'No open MAC stencil for free-slip extension'
   end function

   subroutine prepare_direct(g,b)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(out) :: b
      real(dp) :: v(2)
      integer :: i,j
      associate(nx=>g%nx,ny=>g%ny)
         allocate(b%u(0:nx,-1:ny),b%v(-1:nx,0:ny))
         b%u(:,0:ny-1)=g%u
         b%v(0:nx-1,:)=g%v
         do j=0,ny-1
            do i=0,nx
               if (g%au(i,j)>0) cycle
               v=slip_velocity(g,g%h*[real(i,dp),j+0.5_dp])
               b%u(i,j)=v(1)
            end do
         end do
         do j=0,ny
            do i=0,nx-1
               if (g%av(i,j)>0) cycle
               v=slip_velocity(g,g%h*[i+0.5_dp,real(j,dp)])
               b%v(i,j)=v(2)
            end do
         end do
         ! Constant tangential extension at inlet/outlet and side walls.
         b%u(:,-1)=b%u(:,0)
         b%u(:,ny)=b%u(:,ny-1)
         b%v(-1,:)=b%v(0,:)
         b%v(nx,:)=b%v(nx-1,:)
      end associate
   end subroutine

   pure function sample_direct(g,b,x) result(vel)
      type(disk_field), intent(in) :: g
      type(direct_samples), intent(in) :: b
      real(dp), intent(in) :: x(2)
      real(dp) :: vel(2),q(2)
      q=x/g%h
      ! The first u and v samples now include the half-cell ghost offset.
      call interpolate(b%u,q+[0._dp,0.5_dp],vel(1))
      call interpolate(b%v,q+[0.5_dp,0._dp],vel(2))
   end function
end module
