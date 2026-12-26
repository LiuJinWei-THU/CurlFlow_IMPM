program test_seeds
   use mac_grid, only: dp
   use blue_noise, only: seed_disk
   implicit none
   integer, parameter :: n=26053
   real(dp), allocatable :: x(:,:),y(:,:)
   real(dp) :: r1,r2,sep,mean,cv
   integer :: i,j,counts(0:59,0:59),ix,iy
   allocate(x(2,n),y(2,n))
   call seed_disk(x,1701,r1)
   call seed_disk(y,1701,r2)
   if (maxval(abs(x-y))>0 .or. minval(x)<0 .or. maxval(x)>=1) error stop 'Bounds or repeatability'
   counts=0
   do i=1,n
      ix=int(60*x(1,i))
      iy=int(60*x(2,i))
      counts(ix,iy)=counts(ix,iy)+1
   end do
   mean=real(n,dp)/size(counts)
   cv=sqrt(sum((counts-mean)**2)/size(counts))/mean
   print '(a,f10.7,a,2i4,a,f8.5)', '26053 seeds: exclusion radius ',r1,', count min/max ', &
        minval(counts),maxval(counts),', CV ',cv
   if (minval(counts)==0 .or. cv>0.25_dp) error stop 'Unbalanced initial density'
   ! All pairs on a small independent case; no use of the generator buckets.
   call seed_disk(y(:,1:1000),42,r2)
   sep=1
   do i=2,1000
      do j=1,i-1
         sep=min(sep,norm2(y(:,i)-y(:,j)))
      end do
   end do
   if (sep<r2 .or. r2<0.7_dp/sqrt(1000._dp)) error stop 'Disk spacing'
   print '(a,2f12.8)', '1000 seeds: radius and minimum pair spacing ',r2,sep
end program
