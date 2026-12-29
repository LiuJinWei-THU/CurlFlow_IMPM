program test_disk_direct
   use mac_grid, only: dp
   use disk_grid, only: disk_field,make_disk,closest_wall
   use disk_direct
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   integer, parameter :: nx=15,ny=30
   real(dp), parameter :: h=1._dp/nx,tol=1.e-11_dp,wind(2)=[0.8_dp,1.3_dp]
   type(disk_field) :: g
   type(direct_samples) :: b
   integer :: i,j
   real(dp) :: x(2),v(2),u_error,v_error

   call make_disk(g,nx,ny,h,[0.5_dp,1._dp],0.3_dp,1._dp,tol)
   call prepare_direct(g,b)
   if (.not.all(ieee_is_finite(b%u)).or..not.all(ieee_is_finite(b%v))) error stop 'Nonfinite direct extension'
   u_error=maxval(abs(g%u-b%u(:,0:ny-1)),mask=g%au>0)
   v_error=maxval(abs(g%v-b%v(0:nx-1,:)),mask=g%av>0)
   if (max(u_error,v_error)>tol) error stop 'Changed an open face'
   do j=0,ny,ny
      do i=0,nx,nx
         v=sample_direct(g,b,h*[i,j])
         if (maxval(abs(v-[0._dp,1._dp]))>tol) error stop 'Channel corner sample'
      end do
   end do

   ! A constant fluid velocity must be recovered exactly before tangential
   ! projection even where only a subset of a donor stencil is usable.
   g%u=merge(wind(1),99._dp,g%au>0)
   g%v=merge(wind(2),99._dp,g%av>0)
   call prepare_direct(g,b)
   if (count(g%au<=0)==0.or.count(g%av<=0)==0) error stop 'No blocked test faces'
   do j=0,ny-1
      do i=0,nx
         if (g%au(i,j)>0) cycle
         x=h*[real(i,dp),j+0.5_dp]
         call check_tangent(x,1)
      end do
   end do
   do j=0,ny
      do i=0,nx-1
         if (g%av(i,j)>0) cycle
         x=h*[i+0.5_dp,real(j,dp)]
         call check_tangent(x,2)
      end do
   end do

   ! Affine reconstruction away from the disk tests the two different
   ! half-cell shifts independently of the pressure solution.
   do j=0,ny-1
      do i=0,nx
         b%u(i,j)=h*(i+2*(j+0.5_dp))
      end do
   end do
   do j=0,ny
      do i=0,nx-1
         b%v(i,j)=h*(3*(i+0.5_dp)-j)
      end do
   end do
   x=[0.157_dp,1.782_dp]
   v=sample_direct(g,b,x)
   if (maxval(abs(v-[x(1)+2*x(2),3*x(1)-x(2)]))>tol) error stop 'Staggered bilinear weights'
contains
   subroutine check_tangent(point,component)
      real(dp), intent(in) :: point(2)
      integer, intent(in) :: component
      real(dp) :: cp(2),normal(2),jac(2,2),dist,expected(2),vel(2)
      call closest_wall(g,point,cp,normal,jac,dist)
      expected=wind-dot_product(wind,normal)*normal
      vel=sample_direct(g,b,point)
      if (abs(vel(component)-expected(component))>tol) error stop 'Masked free-slip extension'
   end subroutine
end program
