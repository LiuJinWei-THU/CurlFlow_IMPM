! CE14 position transport: clamped Curl-Flow (C) or direct quadratic velocity (D).
module ce_transport
   use mac_grid, only: dp
   use disk_grid, only: disk_field
   use disk_curl, only: disk_stream,recover_disk,spline_value
   use field_sampling, only: quadratic
   implicit none
   private
   public :: ce_recover,ce_sample,ce_direct,ce_move,wall_residual
   real(dp),parameter :: twopi=2*acos(-1._dp)
contains
   pure subroutine wall_series(co,n,q,ut,integral,angular)
      real(dp),intent(in) :: co(:,0:),n(2),q
      real(dp),intent(out) :: ut,integral,angular
      real(dp) :: a,b,c,e,phase,w(-1:1),dw(-1:1)
      integer :: nt,k,l,j
      nt=size(co,2)
      phase=atan2(n(2),n(1))*nt/twopi
      k=nint(phase)
      call quadratic(phase-k,w,dw)
      a=0
      b=0
      c=0
      e=0
      do l=-1,1
         j=modulo(k+l,nt)
         a=a+co(1,j)*w(l)
         b=b+co(2,j)*w(l)
         c=c+co(1,j)*dw(l)
         e=e+co(2,j)*dw(l)
      end do
      ut=q*(a+b*q)
      integral=q*q*(a/2+b*q/3)
      angular=q*q*(c/2+e*q/3)*nt/twopi
   end subroutine

   subroutine ce_recover(g,s,co)
      type(disk_field),intent(in) :: g
      type(disk_stream),intent(out) :: s
      real(dp),intent(in) :: co(:,0:)
      ! Keep the recovered MAC fluxes and constant solid nodes unchanged.
      ! The C2 blend below supplies the correct first two normal derivatives.
      call recover_disk(g,s)
      if(size(co,1)/=3) error stop 'Bad wall fit'
   end subroutine

   pure subroutine ce_sample(g,s,co,x,vel,psi)
      type(disk_field),intent(in) :: g
      type(disk_stream),intent(in) :: s
      real(dp),intent(in) :: x(2),co(:,0:)
      real(dp),intent(out) :: vel(2)
      real(dp),intent(out),optional :: psi
      real(dp) :: point(2),r2,r,n(2),val,grad(2),ut,ur,angular,integral,pw,q,y,w,dw,vb(2)
      point=min(g%h*[g%nx,g%ny],max(0._dp,x))
      call spline_value(s%nodes,point,val,grad)
      vb=[grad(2),-grad(1)]
      vel=vb
      r2=sum((point-g%center)**2)
      if(r2<(g%radius+2*g%h)**2) then
         r=sqrt(r2)
         if(r<=g%radius) then
            vel=0
            val=s%wall
         else
            n=(point-g%center)/r
            q=(r-g%radius)/g%h
            call wall_series(co,n,q,ut,integral,angular)
            pw=s%wall-g%h*integral
            ur=-g%h*angular/r
            y=.5_dp*q
            w=y**3*(10+y*(-15+6*y))
            dw=15*y*y*(1-y)**2/g%h
            ! Differentiate the complete scalar blend, including the weight.
            vel=w*vb+(1-w)*ur*n+((1-w)*ut-dw*(val-pw))*[-n(2),n(1)]
            val=pw+w*(val-pw)
         end if
      end if
      if(present(psi)) psi=val
   end subroutine

   ! Group D. On each staggered lattice read the projected velocities
   ! directly with the same B-splines as in G2P. Fully covered faces
   ! have zero velocity. This interpolation does not constrain the
   ! continuous normal or tangential trace on the analytic cylinder.
   pure subroutine ce_direct(g,x,vel)
      type(disk_field),intent(in) :: g
      real(dp),intent(in) :: x(2)
      real(dp),intent(out) :: vel(2)
      real(dp) :: q(2),wx(-1:1),wz(-1:1),dw(-1:1),sgn
      integer :: i,j,k,l,a,b,c
      q=min([real(g%nx,dp),real(g%ny,dp)],max(0._dp,x/g%h))
      i=nint(q(1))
      j=nint(q(2)-.5_dp)
      call quadratic(q(1)-i,wx,dw)
      call quadratic(q(2)-.5_dp-j,wz,dw)
      a=max(0,i-1)
      c=min(g%nx,i+1)
      vel=0
      do l=-1,1
         b=min(g%ny-1,max(0,j+l))
         vel(1)=vel(1)+wz(l)*(wx(-1)*g%u(a,b)+wx(0)*g%u(i,b)+wx(1)*g%u(c,b))
      end do
      i=nint(q(1)-.5_dp)
      j=nint(q(2))
      call quadratic(q(1)-.5_dp-i,wx,dw)
      call quadratic(q(2)-j,wz,dw)
      a=max(0,i-1)
      c=min(g%nx-1,i+1)
      k=min(g%nx-1,max(0,i))
      do l=-1,1
         b=j+l
         sgn=1
         if(b<0.or.b>g%ny) then
            b=min(abs(b),2*g%ny-b)
            sgn=-1
         end if
         vel(2)=vel(2)+sgn*wz(l)*(wx(-1)*g%v(a,b)+wx(0)*g%v(k,b)+wx(1)*g%v(c,b))
      end do
   end subroutine

   pure subroutine ce_move(g,s,co,x,dt,guard,direct)
      type(disk_field),intent(in) :: g
      type(disk_stream),intent(in) :: s
      real(dp),intent(in) :: co(:,0:),dt
      real(dp),intent(inout) :: x(2)
      integer,intent(out) :: guard
      logical,intent(in),optional :: direct
      logical :: use_direct
      real(dp) :: u(2),v(2),w(2),d(2),z(2),a,r
      guard=0
      use_direct=.false.
      if(present(direct)) use_direct=direct
      if(use_direct) then
         call ce_direct(g,x,u)
         call ce_direct(g,x+.5_dp*dt*u,v)
         call ce_direct(g,x+.75_dp*dt*v,w)
      else
         call ce_sample(g,s,co,x,u)
         call ce_sample(g,s,co,x+.5_dp*dt*u,v)
         call ce_sample(g,s,co,x+.75_dp*dt*v,w)
      end if
      d=(dt/9)*(2*u+3*v+4*w)
      z=x-g%center
      if(sum(z*z)<(g%radius+g%h)**2) then
         a=min(1._dp,max(0._dp,-dot_product(z,d)/max(sum(d*d),tiny(1._dp))))
         if(sum((z+a*d)**2)<=g%radius**2) then
            ! Shorten a crossing move only. Keep the material point active.
            do while(sum((z+a*d)**2)<=g%radius**2.and.a>1.e-12_dp)
               a=.5_dp*a
            end do
            d=a*d
            if(sum(((x+d)-g%center)**2)<=g%radius**2) d=0
            guard=1
         end if
      end if
      x=x+d
      r=g%h*g%ny
      if(x(2)<0.or.x(2)>r.or.x(1)<0) then
         guard=1
         x(2)=min(r,max(0._dp,x(2)))
         x(1)=max(x(1),0._dp)
      end if
   end subroutine

   subroutine wall_residual(g,s,co,err,direct)
      logical,intent(in),optional :: direct
      logical :: use_direct
      type(disk_field),intent(in) :: g
      type(disk_stream),intent(in) :: s
      real(dp),intent(in) :: co(:,0:)
      real(dp),intent(out) :: err(2)
      real(dp) :: angle,n(2),v(2)
      integer :: j
      err=0
      use_direct=.false.
      if(present(direct)) use_direct=direct
      do j=1,256
         angle=twopi*(j-.35_dp)/256
         n=[cos(angle),sin(angle)]
         if(use_direct) then
            call ce_direct(g,g%center+g%radius*n,v)
         else
            call ce_sample(g,s,co,g%center+g%radius*n,v)
         end if
         err=max(err,abs([dot_product(n,v),n(1)*v(2)-n(2)*v(1)]))
      end do
   end subroutine
end module
