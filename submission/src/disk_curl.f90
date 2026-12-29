! Figures 9 and 19: integrate the open fluxes, then correct the interpolated trace.
module disk_curl
   use mac_grid, only: dp
   use disk_grid, only: disk_field,closest_wall,near_wall
   use field_sampling, only: stream_grid,quadratic
   implicit none
   private
   public :: disk_stream,recover_disk,sample_curl,spline_value

   type :: disk_stream
      type(stream_grid) :: nodes
      real(dp) :: wall,wall_lower,wall_spread,face_error
   end type
contains
   subroutine recover_disk(g,s)
      type(disk_field), intent(in) :: g
      type(disk_stream), intent(out) :: s
      integer :: nx,ny,i,j
      real(dp) :: opposite,err,scale
      nx=g%nx
      ny=g%ny
      s%nodes%h=g%h
      allocate(s%nodes%psi(-1:nx+1,-1:ny+1))
      associate(p=>s%nodes%psi)
         if (g%horizontal) then
            ! Bottom wall = 0, top wall = total inlet flux.
            opposite=g%h*ny*g%speed
            p(:,0)=0
            do j=0,ny-1
               p(0:nx,j+1)=p(0:nx,j)+g%h*g%au(:,j)*g%u(:,j)
            end do
            s%face_error=maxval(abs((p(1:nx,0:ny)-p(0:nx-1,0:ny))/g%h+g%av*g%v))
            err=maxval(abs(p(0:nx,ny)-opposite))
         else
            opposite=-g%h*nx*g%speed
            p(0,:)=0
            do j=0,ny
               do i=0,nx-1
                  p(i+1,j)=p(i,j)-g%h*g%av(i,j)*g%v(i,j)
               end do
            end do
            s%face_error=maxval(abs((p(0:nx,1:ny)-p(0:nx,0:ny-1))/g%h-g%au*g%u))
            err=maxval(abs(p(nx,0:ny)-opposite))
         end if
         ! Check the unswept edges and all independent wall values BEFORE
         ! assigning a common constant. A zero-length solid edge carries no flux.
         associate(q=>p(0:nx,0:ny))
            s%wall=sum(q,mask=g%body==1)/count(g%body==1)
            s%wall_spread=maxval(abs(q-s%wall),mask=g%body==1)
            s%wall_lower=s%wall
            if (g%jagged) then
               s%wall_lower=sum(q,mask=g%body==2)/count(g%body==2)
               s%wall_spread=max(s%wall_spread,maxval(abs(q-s%wall_lower),mask=g%body==2))
            end if
            err=max(s%face_error*g%h,s%wall_spread,err)
            scale=max(abs(opposite),g%h)
            if (err>1.e-8_dp*scale) error stop 'Stream sweep violates flux compatibility'
            where (g%body==1) q=s%wall
            if (g%jagged) then
               where (g%body==2) q=s%wall_lower
            end if
         end associate
         ! Linear continuation through the open ends. Odd reflection about
         ! each side wall's own constant, including the corner ghosts.
         if (g%horizontal) then
            p(0:nx,ny)=opposite
            p(-1,0:ny)=2*p(0,0:ny)-p(1,0:ny)
            p(nx+1,0:ny)=2*p(nx,0:ny)-p(nx-1,0:ny)
            p(:,-1)=-p(:,1)
            p(:,ny+1)=2*opposite-p(:,ny-1)
         else
            p(nx,0:ny)=opposite
            p(0:nx,-1)=2*p(0:nx,0)-p(0:nx,1)
            p(0:nx,ny+1)=2*p(0:nx,ny)-p(0:nx,ny-1)
            p(-1,:)=-p(1,:)
            p(nx+1,:)=2*opposite-p(nx-1,:)
         end if
      end associate
   end subroutine

   ! A query and its closest point generally use DIFFERENT 3 by 3 stencils.
   pure subroutine spline_value(s,x,val,grad)
      type(stream_grid), intent(in) :: s
      real(dp), intent(in) :: x(2)
      real(dp), intent(out) :: val,grad(2)
      real(dp) :: q(2),wx(-1:1),wy(-1:1),dx(-1:1),dy(-1:1),v
      integer :: i,j,a,b
      q=x/s%h
      i=nint(q(1))
      j=nint(q(2))
      call quadratic(q(1)-i,wx,dx)
      call quadratic(q(2)-j,wy,dy)
      val=0
      grad=0
      do b=-1,1
         do a=-1,1
            v=s%psi(i+a,j+b)
            val=val+v*wx(a)*wy(b)
            grad=grad+v*[dx(a)*wy(b),wx(a)*dy(b)]
         end do
      end do
      grad=grad/s%h
   end subroutine

   pure subroutine sample_curl(g,s,x,vel,value)
      type(disk_field), intent(in) :: g
      type(disk_stream), intent(in) :: s
      real(dp), intent(in) :: x(2)
      real(dp), intent(out) :: vel(2)
      real(dp), intent(out), optional :: value
      real(dp) :: val,grad(2),cp(2),n(2),jac(2,2),d,r,w,offset,base,dwall(2)
      integer :: body
      call spline_value(s%nodes,x,val,grad)
      if (near_wall(g,x)) then
         call closest_wall(g,x,cp,n,jac,d,body)
         if (d<g%h) then
            call spline_value(s%nodes,cp,base,dwall)
            r=max(0._dp,d/g%h)
            w=(1-r)**2*(1+2*r)
            offset=merge(s%wall,s%wall_lower,body==1)-base
            ! Eq. (13): differentiate both the closest point and smoothstep.
            val=val+w*offset
            grad=grad-w*matmul(transpose(jac),dwall)-offset*(6*r*(1-r)/g%h)*n
         end if
      end if
      vel=[grad(2),-grad(1)]
      if (present(value)) value=val
   end subroutine
end module
