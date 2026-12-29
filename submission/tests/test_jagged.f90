program test_jagged
   use mac_grid, only: dp
   use disk_grid, only: disk_field,closest_wall,in_obstacle
   use disk_curl, only: disk_stream,sample_curl,recover_disk
   use disk_trace, only: first_contact
   use tunnel_flow, only: init_tunnel
   use jagged_geometry, only: jagged_level,strip_vertex
   implicit none
   integer :: n
   do n=20,60,40
      call check(n)
   end do
contains
   subroutine check(ny)
      integer, intent(in) :: ny
      type(disk_field) :: g
      type(disk_stream) :: s
      real(dp) :: x(2),v(2),p,h,e(2),normal(2),cp(2),jac(2,2),d,alpha,t(2),mid(2)
      real(dp) :: error,wall(2),y(2),offset,phi,z(2),dist,raw(2)
      integer :: k,j,label
      logical :: hit
      h=1._dp/ny
      call init_tunnel(g,3*ny,ny,h,[0.63_dp,0.42_dp],0.3_dp,1._dp,1.e-11_dp,.true.)
      call recover_disk(g,s)
      wall=[s%wall,s%wall_lower]
      if (minval(wall)<=0.or.maxval(wall)>=1.or.wall(1)-wall(2)<0.05_dp) error stop 'Gap blocked'
      if (g%div_after>1.e-11_dp.or.s%wall_spread>1.e-10_dp) error stop 'Bad flux sweep'
      error=0
      do k=1,g%nseg
         e=g%p2(:,k)-g%p1(:,k)
         mid=0.5_dp*(g%p2(:,k)+g%p1(:,k))
         t=e/norm2(e)
         normal=[t(2),-t(1)]
         call sample_curl(g,s,mid,v,p)
         error=max(error,abs(p-wall(g%owner(k))),abs(dot_product(v,normal)))
         offset=min(norm2(e)*0.05_dp,h*1.e-3_dp)
         x=mid+normal*offset
         y=mid-normal*offset
         if (in_obstacle(g,x).or..not.in_obstacle(g,y)) error stop 'Invalid edge orientation'
         call closest_wall(g,x,cp,v,jac,d,label)
         if (label/=g%owner(k).or.abs(d-offset)>1.e-11_dp) error stop 'Wrong nearest strip'
         if (norm2(cp-mid)>1.e-11_dp.or.norm2(v-normal)>1.e-11_dp) error stop 'Wrong nearest point'
         call first_contact(g,x,y,hit,alpha)
         if (.not.hit.or.abs(alpha-0.5_dp)>1.e-7_dp) error stop 'Missed local contact'
      end do
      if (error>1.e-10_dp) error stop 'Non-constant wall or nonzero wall-normal velocity'

      ! Both endpoints in fluid, potentially several hits along this chord.
      x=[1.125_dp,0.96_dp]
      y=[1.125_dp,0.04_dp]
      call first_contact(g,x,y,hit,alpha)
      if (.not.hit.or.alpha>=0.5_dp.or.in_obstacle(g,y)) error stop 'Skipped first strip'
      call closest_wall(g,x+alpha*(y-x),cp,v,jac,d,label)
      if (label/=1.or.abs(d)>1.e-12_dp) error stop 'Contact not at first wall'
      do k=1,2
         do j=0,13
            call jagged_level(strip_vertex(k,j),phi,label)
            if (abs(phi)>1.e-12_dp.or.k/=label) error stop 'Strip vertex'
         end do
      end do
      ! Cross-check local segment search and both signs against an exhaustive
      ! minimum, including concave corners and the narrow passage.
      do j=0,350
         x=[0.87_dp+mod(j*37,131)*0.009_dp,0.06_dp+mod(j*97,179)*0.005_dp]
         call closest_wall(g,x,cp,v,jac,d,label)
         dist=huge(1._dp)
         do k=1,g%nseg
            raw=g%p2(:,k)-g%p1(:,k)
            z=x-g%p1(:,k)
            alpha=max(0._dp,min(1._dp,dot_product(z,raw)/sum(raw**2)))
            dist=min(dist,norm2(z-alpha*raw))
         end do
         if (abs(abs(d)-dist)>1.e-11_dp) error stop 'Inexact closest-wall search'
         if (dist>1.e-11_dp.and.((d<0).neqv.in_obstacle(g,x))) error stop 'Wrong wall side'
      end do
      print *,ny,g%nseg,wall,error
   end subroutine
end program
