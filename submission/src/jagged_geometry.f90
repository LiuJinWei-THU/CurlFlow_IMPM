! Fig. 19: two disjoint zigzag strips. Lengths estimated from the fine
! panel, using H=1 and centering its two-height view in the 3H tunnel.
module jagged_geometry
   use mac_grid, only: dp
   implicit none
   private
   public :: jagged_level, strip_vertex
   real(dp), parameter :: left=0.924_dp, pitch=0.358_dp, top=0.842_dp
   real(dp), parameter :: depth=0.28_dp, thickness=0.14_dp, spacing=0.30_dp
contains
   ! Each contour has seven upper and seven lower vertices, CCW.
   pure function strip_vertex(body,k) result(p)
      integer, intent(in) :: body,k
      integer :: i
      real(dp) :: p(2)
      i=merge(6-k,k-7,k<7)
      p=[left+0.5_dp*pitch*i,top-spacing*(body-1)-depth*mod(i,2)]
      if (k>=7) p(2)=p(2)-thickness
   end function

   ! Exact signed Euclidean distance to the union, before nodal sampling.
   pure subroutine jagged_level(x,phi,body)
      real(dp), intent(in) :: x(2)
      real(dp), intent(out) :: phi
      integer, intent(out) :: body
      real(dp) :: a(2),b(2),e(2),q(2),u,best,d2
      integer :: j,k
      logical :: inside
      phi=huge(1._dp)
      body=0
      do j=1,2
         inside=.false.
         best=huge(1._dp)
         a=strip_vertex(j,13)
         do k=0,13
            b=strip_vertex(j,k)
            e=b-a
            q=x-a
            u=max(0._dp,min(1._dp,dot_product(q,e)/dot_product(e,e)))
            d2=sum((q-u*e)**2)
            best=min(best,d2)
            if ((a(2)>x(2)).neqv.(b(2)>x(2))) then
               if (q(1)<q(2)*e(1)/e(2)) inside=.not.inside
            end if
            a=b
         end do
         if (inside.or.sqrt(best)<phi) then
            phi=merge(-sqrt(best),sqrt(best),inside)
            body=j
         end if
         if (inside) return
      end do
   end subroutine
end module
