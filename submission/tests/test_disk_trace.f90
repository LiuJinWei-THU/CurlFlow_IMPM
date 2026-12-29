program test_disk_trace
   use mac_grid, only: dp
   use disk_grid, only: disk_field,make_disk
   use disk_direct, only: direct_samples,prepare_direct
   use disk_curl, only: disk_stream,recover_disk,sample_curl
   use disk_trace
   implicit none
   type(disk_field) :: g
   type(direct_samples) :: b
   type(disk_stream) :: s
   real(dp), parameter :: h=1._dp/15,section=27*h,tol=1.e-10_dp
   real(dp) :: x(2),y(2),a,reference,gap,coarse,dt,elapsed
   logical :: hit
   integer :: i,step,event
   call make_disk(g,15,30,h,[0.5_dp,1._dp],0.3_dp,1._dp,1.e-11_dp)
   call prepare_direct(g,b)
   call recover_disk(g,s)
   ! Both endpoints are outside. Detect entry even at a tangent grid vertex.
   x=[0.1_dp,1._dp]
   y=[0.9_dp,1._dp]
   call first_contact(g,x,y,hit,a)
   if (.not.hit.or.abs(a-0.125_dp)>tol) error stop 'First contact'
   call first_contact(g,[0.2_dp,1._dp],x,hit,a)
   if (hit) error stop 'Departure from wall counted as a hit'

   ! A frozen 2D curl trajectory lies on its starting level set. Compute
   ! the central gap via bisection at y=27h independently of advection.
   reference=(contour_x(0.51_dp)-contour_x(0.49_dp))/h
   print '(a,f12.8)','Level-set gap/h ',reference
   if (reference<0.29_dp.or.reference>0.33_dp) error stop 'Level-set crossing'
   do i=0,2
      dt=0.02_dp*h/2**i
      x=[0.49_dp,0.3_dp*h]
      do step=1,ceiling(4._dp/dt)
         call next_point(g,b,s,'c',x,dt,y,elapsed,event)
         if (event/=ongoing) error stop 'Premature end of streamline'
         if (y(2)>=section) exit
         x=y
      end do
      if (y(2)<section) error stop 'No crossing'
      gap=(1-2*(x(1)+(section-x(2))*(y(1)-x(1))/(y(2)-x(2))))/h
      print '(a,2f12.8)','dt U/h and measured gap/h ',dt/h,gap
      if (i==0) coarse=abs(gap-reference)
      if (i==2.and.abs(gap-reference)>max(0.002_dp,coarse)) error stop 'Large trajectory error'
   end do
contains
   function contour_x(seed) result(mid)
      real(dp), intent(in) :: seed
      real(dp) :: mid,target,val,v(2),lo,hi
      integer :: k
      call sample_curl(g,s,[seed,0.3_dp*h],v,target)
      lo=0
      hi=1
      do k=1,50
         mid=0.5_dp*(lo+hi)
         call sample_curl(g,s,[mid,section],v,val)
         if (val>target) then
            lo=mid
         else
            hi=mid
         end if
      end do
   end function
end program
