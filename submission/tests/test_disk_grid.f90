program test_disk_grid
   use mac_grid, only: dp
   use disk_grid, only: disk_field,make_disk,closest_wall
   implicit none
   type(disk_field) :: g
   integer, parameter :: nx=15,ny=30
   real(dp), parameter :: h=1._dp/nx,tol=1.e-10_dp
   real(dp) :: cp(2),normal(2),jac(2,2),dist,f,mid(2),edge(2),t(2),outside(2)
   integer :: k

   call make_disk(g,nx,ny,h,[0.5_dp,1._dp],4.5_dp*h,1._dp,tol)
   call check_flux(g)
   if (g%nseg/=34) error stop 'Unexpected contour at tangent grid vertices'
   if (abs(g%av(2,15)-1)>tol .or. g%av(3,15)>tol .or. abs(g%au(3,14)-1)>tol) &
      error stop 'Apertures at tangent vertex'
   f=(sqrt(25.25_dp)-4.5_dp)/(sqrt(25.25_dp)-sqrt(16.25_dp))
   if (abs(g%au(7,19)-f)>tol) error stop 'Linear level set fraction'
   if (maxval(abs(g%u+g%u(nx:0:-1,:)))>tol .or. maxval(abs(g%v-g%v(nx-1:0:-1,:)))>tol) &
      error stop 'Lateral reflection symmetry'
   if (g%div_before<1 .or. g%iterations<1 .or. maxval(g%v)<=1) error stop 'No flow deflection'
   do k=1,g%nseg
      edge=g%p2(:,k)-g%p1(:,k)
      mid=(g%p1(:,k)+g%p2(:,k))/2
      if (norm2(edge)<tol) error stop 'Degenerate contour edge'
      t=edge/norm2(edge)
      outside=[t(2),-t(1)]
      if (dot_product(outside,mid-g%center)<=0) error stop 'Contour orientation'
      call closest_wall(g,mid+0.1_dp*h*outside,cp,normal,jac,dist)
      if (norm2(cp-mid)>tol .or. norm2(normal-outside)>tol .or. abs(dist-0.1_dp*h)>tol) &
         error stop 'Closest wall projection'
      if (norm2(matmul(jac,t)-t)>tol .or. norm2(matmul(jac,normal))>tol) error stop 'Closest wall Jacobian'
      call closest_wall(g,mid-0.001_dp*h*outside,cp,normal,jac,dist)
      if (abs(dist+0.001_dp*h)>tol) error stop 'Solid sign'
   end do
   call closest_wall(g,[2.5_dp*h,1._dp],cp,normal,jac,dist)
   if (maxval(abs(jac))>tol .or. abs(dist-0.5_dp*h)>tol) error stop 'Corner cone'

   ! Check asymmetric cuts as well, without relying on reflection cancellations.
   call make_disk(g,nx,ny,h,[0.46_dp,1.12_dp],4.2_dp*h,0.75_dp,tol)
   call check_flux(g)
contains
   subroutine check_flux(d)
      type(disk_field), intent(in) :: d
      integer :: i,j
      real(dp) :: balance
      if (min(minval(d%au),minval(d%av))<0 .or. max(maxval(d%au),maxval(d%av))>1) &
         error stop 'Invalid aperture'
      if (maxval(abs(d%u),mask=d%au<=0)>tol .or. maxval(abs(d%v),mask=d%av<=0)>tol) &
         error stop 'Velocity in blocked face'
      if (maxval(abs(d%u(0,:)))>tol .or. maxval(abs(d%u(nx,:)))>tol) error stop 'Side wall'
      if (maxval(abs(d%v(:,0)-d%speed))>tol .or. maxval(abs(d%v(:,ny)-d%speed))>tol) error stop 'End flux'
      do j=0,ny
         if (abs(sum(d%av(:,j)*d%v(:,j))*h-d%speed)>tol) error stop 'Cross section flux'
      end do
      do j=0,ny-1
         do i=0,nx-1
            balance=d%au(i+1,j)*d%u(i+1,j)+d%av(i,j+1)*d%v(i,j+1) &
                  -d%au(i,j)*d%u(i,j)-d%av(i,j)*d%v(i,j)
            if (abs(balance)>tol*h) error stop 'Local conservation'
         end do
      end do
      print '(a,2i5,2es15.5)', 'Segments, iterations, divergence before/after ', &
         d%nseg,d%iterations,d%div_before,d%div_after
   end subroutine
end program
