! Two reconstructions of the same projected MAC velocity, on a closed square.
module field_sampling
   use mac_grid, only: dp,mac_field
   implicit none
   private
   public :: stream_grid, recover_stream, bilinear, curl_flow, quadratic

   type :: stream_grid
      real(dp) :: h
      real(dp), allocatable :: psi(:,:)
   end type
contains
   ! Query points are inside the closed square, including points on walls.
   ! Offset the two lattices independently; no cell-centred velocity averaging.
   pure function bilinear(g,x) result(vel)
      type(mac_field), intent(in) :: g
      real(dp), intent(in) :: x(2)
      real(dp) :: vel(2),q(2),a,b
      integer :: i,j
      q=x/g%h
      i=min(floor(q(1)),g%n-1)
      j=floor(q(2)-0.5_dp)
      a=q(1)-i
      b=q(2)-0.5_dp-j
      vel(1)=(1-b)*((1-a)*g%u(i,j)+a*g%u(i+1,j)) + &
                  b*((1-a)*g%u(i,j+1)+a*g%u(i+1,j+1))

      i=floor(q(1)-0.5_dp)
      j=min(floor(q(2)),g%n-1)
      a=q(1)-0.5_dp-i
      b=q(2)-j
      vel(2)=(1-b)*((1-a)*g%v(i,j)+a*g%v(i+1,j)) + &
                  b*((1-a)*g%v(i,j+1)+a*g%v(i+1,j+1))
   end function

   ! Curl-Flow, Eqs. (5)-(8) and Fig. 6. This sweep needs projected input.
   subroutine recover_stream(g,s,face_error,wall_error)
      type(mac_field), intent(in) :: g
      type(stream_grid), intent(out) :: s
      real(dp), intent(out) :: face_error,wall_error
      integer :: i,j,n
      n=g%n
      s%h=g%h
      allocate(s%psi(-1:n+1,-1:n+1))
      associate(p=>s%psi)
         p(0,0)=0
         do j=0,n-1
            p(0,j+1)=p(0,j)+g%h*g%u(0,j)
         end do
         do j=0,n
            do i=0,n-1
               p(i+1,j)=p(i,j)-g%h*g%v(i,j)
            end do
         end do
         ! Check the unswept edges AND the constant-wall condition before
         ! removing accumulated pressure-solve and floating point error.
         face_error=maxval(abs((p(0:n,1:n)-p(0:n,0:n-1))/g%h-g%u(0:n,0:n-1)))
         wall_error=max(maxval(abs(p(0,0:n))),maxval(abs(p(n,0:n))), &
                        maxval(abs(p(0:n,0))),maxval(abs(p(0:n,n))))
         if (max(face_error,wall_error/g%h)>1.e-8_dp) error stop 'Stream sweep: inconsistent MAC fluxes'
         p(0,0:n)=0
         p(n,0:n)=0
         p(0:n,0)=0
         p(0:n,n)=0

         ! For these grid-aligned walls, odd reflection makes the continuous
         ! wall trace zero (1/8, 3/4, 1/8), so the offset in Eq. (13) vanishes.
         ! Extend in y AFTER x, reflecting the four diagonal ghost nodes twice.
         p(-1,0:n)=-p(1,0:n)
         p(n+1,0:n)=-p(n-1,0:n)
         p(-1:n+1,-1)=-p(-1:n+1,1)
         p(-1:n+1,n+1)=-p(-1:n+1,n-1)
      end associate
   end subroutine

   pure subroutine quadratic(r,w,dw)
      real(dp), intent(in) :: r
      real(dp), intent(out) :: w(-1:1),dw(-1:1)
      w=[0.5_dp*(0.5_dp-r)**2,0.75_dp-r*r,0.5_dp*(0.5_dp+r)**2]
      dw=[r-0.5_dp,-2*r,r+0.5_dp]
   end subroutine

   ! Analytic rotated gradient of the 3x3 tensor product, not a finite difference.
   pure function curl_flow(s,x) result(vel)
      type(stream_grid), intent(in) :: s
      real(dp), intent(in) :: x(2)
      real(dp) :: vel(2),q(2),wx(-1:1),wy(-1:1),dx(-1:1),dy(-1:1),p
      integer :: i,j,a,b
      q=x/s%h
      i=nint(q(1))
      j=nint(q(2))
      call quadratic(q(1)-i,wx,dx)
      call quadratic(q(2)-j,wy,dy)
      vel=0
      do b=-1,1
         do a=-1,1
            p=s%psi(i+a,j+b)
            vel(1)=vel(1)+p*wx(a)*dy(b)
            vel(2)=vel(2)-p*dx(a)*wy(b)
         end do
      end do
      vel=vel/s%h
   end function
end module
