! Deterministic Poisson-disk seeding of a unit-height rectangle.
module blue_noise
   use iso_fortran_env, only: int64
   use mac_grid, only: dp
   implicit none
   private
   public :: seed_disk,uniform
contains
   ! Reproducible across Fortran runtimes; product fits in signed 64 bits.
   real(dp) function uniform(state)
      integer(int64), intent(inout) :: state
      state=mod(48271_int64*state,2147483647_int64)
      uniform=real(state,dp)/2147483647._dp
   end function

   subroutine seed_disk(x,seed,radius,width)
      real(dp), intent(out) :: x(:,:),radius
      integer, intent(in) :: seed
      real(dp), intent(in), optional :: width
      real(dp) :: span
      integer(int64) :: state
      integer :: count,n,i,k,attempt
      real(dp), allocatable :: pool(:,:)
      n=size(x,2)
      if (size(x,1)/=2 .or. n<1 .or. seed<1 .or. seed>=2147483647) error stop 'Invalid seed_disk input'
      span=1
      if (present(width)) span=width
      if (span<=0) error stop 'Invalid seeding width'
      radius=0.797_dp*sqrt(span)/sqrt(real(n,dp))
      ! Finish covering the domain before taking a random subset. Stopping
      ! the active front at n points could leave an unseeded corner.
      do attempt=1,20
         state=seed
         call fill_disk(radius,span,state,pool,count)
         if (count>=n) exit
         radius=radius*0.99_dp
      end do
      if (count<n) error stop 'Failed to generate enough blue-noise seeds'
      do i=1,n
         k=1+int(uniform(state)*count)
         x(:,i)=pool(:,k)
         pool(:,k)=pool(:,count)
         count=count-1
      end do
   end subroutine

   ! Grow a Bridson active set. Each spatial bucket can hold at most one point.
   subroutine fill_disk(r,span,state,pool,count)
      real(dp), intent(in) :: r,span
      integer(int64), intent(inout) :: state
      real(dp), allocatable, intent(out) :: pool(:,:)
      integer, intent(out) :: count
      real(dp) :: cell,q(2),theta,dist
      integer, allocatable :: bucket(:,:),active(:)
      integer :: m,mx,nactive,slot,trial,i,j,ix,iy,idx
      cell=r/sqrt(2._dp)
      m=ceiling(1/cell)
      mx=ceiling(span/cell)
      allocate(bucket(0:mx-1,0:m-1),pool(2,mx*m),active(mx*m))
      bucket=0
      count=1
      pool(1,1)=span*uniform(state)
      pool(2,1)=uniform(state)
      bucket(int(pool(1,1)/cell),int(pool(2,1)/cell))=1
      active(1)=1
      nactive=1
      do while (nactive>0)
         slot=1+int(uniform(state)*nactive)
         candidates: do trial=1,30
            theta=2*acos(-1._dp)*uniform(state)
            dist=r*sqrt(1+3*uniform(state))
            q=pool(:,active(slot))+dist*[cos(theta),sin(theta)]
            if (any(q<0) .or. q(1)>=span .or. q(2)>=1) cycle
            ix=int(q(1)/cell)
            iy=int(q(2)/cell)
            do j=max(0,iy-2),min(m-1,iy+2)
               do i=max(0,ix-2),min(mx-1,ix+2)
                  idx=bucket(i,j)
                  if (idx==0) cycle
                  if (sum((q-pool(:,idx))**2)<r*r) cycle candidates
               end do
            end do
            count=count+1
            pool(:,count)=q
            bucket(ix,iy)=count
            nactive=nactive+1
            active(nactive)=count
            exit candidates
         end do candidates
         if (trial>30) then
            active(slot)=active(nactive)
            nactive=nactive-1
         end if
      end do
   end subroutine
end module
