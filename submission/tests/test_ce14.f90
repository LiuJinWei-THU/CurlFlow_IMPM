! Check the scalar wall blend independently of a full cylinder run.
program test_ce14
   use mac_grid, only: dp
   use disk_grid, only: disk_field,init_geometry
   use disk_curl, only: disk_stream
   use ce_transport, only: ce_sample,ce_move,wall_residual,ce_direct
   implicit none
   type(disk_field) :: g
   type(disk_stream) :: s
   integer,parameter :: ny=100,nx=200,nt=90
   real(dp) :: co(3,0:nt-1),v(2),x(2),a,b,phi,eps,dir(2),value,grad(2),vp(2),vm(2)
   real(dp) :: err(2),angle,n(2),div,u0(2),h
   integer :: i,j,k,l,guard
   h=10._dp/ny
   call init_geometry(g,nx,ny,h,[5.5_dp,5._dp],.5_dp,1._dp,1.e-11_dp)
   s%nodes%h=h
   allocate(s%nodes%psi(-1:nx+1,-1:ny+1))
   do j=-1,ny+1
      do i=-1,nx+1
         s%nodes%psi(i,j)=h*j+.012_dp*cos(2*h*i)*sin(h*j)
      end do
   end do
   s%wall=5
   do i=0,nt-1
      angle=2*acos(-1._dp)*i/nt
      co(:,i)=[.4_dp*cos(angle)+.2_dp*sin(2*angle),.1_dp*sin(angle),0._dp]
   end do
   call wall_residual(g,s,co,err)
   if(maxval(err)>1.e-11_dp) error stop 'Nonzero wall trace'
   eps=1.e-6_dp
   do k=1,19
      angle=.23_dp+k*.136_dp
      n=[cos(angle),sin(angle)]
      do l=1,3
         x=g%center+(g%radius+h*(.19_dp+.54_dp*(l-1)))*n
         call ce_sample(g,s,co,x,v,phi)
         div=0
         do j=1,2
            dir=0
            dir(j)=eps
            call ce_sample(g,s,co,x+dir,vp,a)
            call ce_sample(g,s,co,x-dir,vm,b)
            grad(j)=(a-b)/(2*eps)
            div=div+(vp(j)-vm(j))/(2*eps)
         end do
         if(maxval(abs(v-[grad(2),-grad(1)]))>2.e-7_dp) error stop 'Missing derivative in wall blend'
         if(abs(div)>1.e-5_dp) error stop 'Nonzero divergence in blend'
         call ce_sample(g,s,co,x,vp,value)
         if(abs(value-phi)>1.e-14_dp) error stop 'Nonreproducible scalar'
      end do
   end do
   co=0
   co(1,:)=.6_dp
   x=g%center+[g%radius+1.e-5_dp*h,0._dp]
   call ce_sample(g,s,co,x,v)
   if(abs(v(2)/1.e-5_dp-.6_dp)>1.e-4_dp) error stop 'Wrong wall shear rate'
   x=g%center+[g%radius,0._dp]
   u0=x
   call ce_move(g,s,co,x,.01_dp,guard)
   if(norm2(x-u0)>1.e-12_dp) error stop 'Stationary boundary moved'
   ! Check D on linear fields with exact staggered offsets.
   do j=0,ny-1
      do i=0,nx
         g%u(i,j)=2*h*i-.3_dp*h*(j+.5_dp)
      end do
   end do
   do j=0,ny
      do i=0,nx-1
         g%v(i,j)=.23_dp*h*(i+.5_dp)+h*j
      end do
   end do
   x=[7.123_dp,5.043_dp]
   call ce_direct(g,x,v)
   if(maxval(abs(v-[2*x(1)-.3_dp*x(2),.23_dp*x(1)+x(2)]))>1.e-12_dp) error stop 'D staggered samples'
   g%u=1
   g%v(:,0)=0
   g%v(:,ny)=0
   do i=0,1
      call ce_direct(g,[0._dp,10._dp*i],v)
      if(maxval(abs(v-[1._dp,0._dp]))>1.e-12_dp) error stop 'D free-slip corner'
      call ce_direct(g,[20._dp,10._dp*i],v)
      if(maxval(abs(v-[1._dp,0._dp]))>1.e-12_dp) error stop 'D exit corner'
   end do
   g%v=0
   x=[4.999_dp,5._dp]
   call ce_move(g,s,co,x,.01_dp,guard,.true.)
   if(guard/=1.or.x(1)>=5._dp.or.x(1)<4.999_dp) error stop 'D segment guard'
   print *, 'CE14 wall blend, D interpolation, direct contact and free-slip tests passed'
end program
