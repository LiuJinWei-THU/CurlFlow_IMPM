! MAC material-point transfers for the long CE-MPM channel. Velocities
! and lengths are in U and D, and one mass unit is rho*h^2/4.
module ce_material
   use mac_grid, only: dp
   use disk_grid, only: disk_field
   use disk_curl, only: disk_stream
   use ce_projection
   use ce_transport, only: ce_move
!$ use omp_lib
   implicit none
   private
   public :: particles,grid_work,launch,scatter,viscous,gather_move,arrivals,coverage,particle_probe
   type :: particles
      integer :: number=0,initial=0,born=0,exited=0,inserted=0,merged=0
      real(dp) :: next_entry=0,departed=0
      real(dp), allocatable :: x(:,:),v(:,:),tag(:),mass(:)
   end type
   type :: grid_work
      integer :: threads
      real(dp),allocatable :: mass(:,:),mom(:,:),u(:),old(:),new(:),weight(:)
      integer,allocatable :: hits(:,:),donor(:,:)
   end type
contains
   ! Tensor product quadratic cardinal B-spline with gradients measured
   ! in cell units. Mirror the vertical component at both free-slip walls.
   pure subroutine basis(x,inv,nx,ny,ind,w,dx,dz)
      real(dp),intent(in) :: x(2),inv
      integer,intent(in) :: nx,ny
      integer,intent(out) :: ind(9,2)
      real(dp),intent(out) :: w(9,2),dx(9,2),dz(9,2)
      real(dp) :: q,r,wx(3),wz(3),gx(3),gz(3),signz
      integer :: a,b,i,j,k,ix,iz,c,base,xmax,zmax,stride
      do c=1,2
         q=x(1)*inv-.5_dp*(c-1)
         r=x(2)*inv-.5_dp*(2-c)
         ix=nint(q)
         iz=nint(r)
         q=q-ix
         r=r-iz
         wx=[.5_dp*(.5_dp-q)**2,.75_dp-q*q,.5_dp*(.5_dp+q)**2]
         wz=[.5_dp*(.5_dp-r)**2,.75_dp-r*r,.5_dp*(.5_dp+r)**2]
         gx=[q-.5_dp,-2*q,q+.5_dp]
         gz=[r-.5_dp,-2*r,r+.5_dp]
         xmax=nx+1-c
         zmax=ny+c-2
         stride=xmax+1
         base=1+(c-1)*(nx+1)*ny
         do b=1,3
            j=iz+b-2
            signz=1
            if(c==2.and.(j<0.or.j>ny)) then
               signz=-1
               j=abs(j)
               if(j>ny) j=2*ny-j
            end if
            j=min(zmax,max(0,j))
            do a=1,3
               i=min(xmax,max(0,ix+a-2))
               k=a+3*(b-1)
               ind(k,c)=base+j*stride+i
               w(k,c)=signz*wx(a)*wz(b)
               dx(k,c)=signz*gx(a)*wz(b)
               dz(k,c)=signz*wx(a)*gz(b)
            end do
         end do
      end do
   end subroutine

   subroutine launch(g,op,field,p,z,seed,jitter,threads)
      type(disk_field),intent(in) :: g
      type(ce_system),intent(in) :: op
      real(dp),intent(in) :: field(:),jitter
      integer,intent(in) :: seed,threads
      type(particles),intent(out) :: p
      type(grid_work),intent(out) :: z
      integer :: nx,ny,nf,limit,i,j,m,c,k,randlen,ind(9,2)
      integer,allocatable :: seeds(:)
      real(dp) :: x(2),rand(2),w(9,2),dx(9,2),dz(9,2)
      nx=g%nx
      ny=g%ny
      nf=op%nfaces
      limit=6*nx*ny
      z%threads=1
!$    ! Fixed upper bound for the thread-private scatter buffers.
!$    call omp_set_num_threads(threads)
!$    z%threads=threads
      if(threads<1) error stop 'Invalid thread count'
      allocate(z%mass(nf,z%threads),z%mom(nf,z%threads),z%u(nf),z%old(nf),z%new(nf),z%weight(nf))
      allocate(z%hits(0:nx-1,0:ny-1),z%donor(0:nx-1,0:ny-1))
      allocate(p%x(2,limit),p%v(2,limit),p%tag(limit),p%mass(limit))
      call random_seed(size=randlen)
      allocate(seeds(randlen))
      seeds=[(seed+139*i,i=1,randlen)]
      call random_seed(put=seeds)
      m=0
      do j=0,2*ny-1
         do i=0,2*nx-1
            call random_number(rand)
            x=g%h*(.5_dp*([i,j]+.5_dp)+jitter*(2*rand-1))
            if(sum((x-g%center)**2)<=g%radius**2) cycle
            m=m+1
            p%x(:,m)=x
            p%tag(m)=x(2)
            p%mass(m)=1
            call basis(x,1/g%h,nx,ny,ind,w,dx,dz)
            do c=1,2
               p%v(c,m)=0
               do k=1,9
                  p%v(c,m)=p%v(c,m)+w(k,c)*field(ind(k,c))
               end do
            end do
         end do
      end do
      p%number=m
      p%initial=m
      p%next_entry=.25_dp*g%h
      call read_grid(g,z%u)
   end subroutine

   subroutine scatter(g,op,p,z,missing,minmass)
      type(disk_field),intent(in) :: g
      type(ce_system),intent(inout) :: op
      type(particles),intent(in) :: p
      type(grid_work),intent(inout) :: z
      integer,intent(out) :: missing
      real(dp),intent(out) :: minmass
      integer :: l,th,k,c,i,ix(9,2),nx,ny
      real(dp) :: inv,dm,w(9,2),dx(9,2),dz(9,2)
      nx=g%nx
      ny=g%ny
      inv=1/g%h
      z%mass=0
      z%mom=0
!$omp parallel private(th,l,ix,w,dx,dz,c,k,i,dm)
      th=1
!$    th=omp_get_thread_num()+1
!$omp do schedule(static)
      do l=1,p%number
         call basis(p%x(:,l),inv,nx,ny,ix,w,dx,dz)
         do c=1,2
            do k=1,9
               i=ix(k,c)
               dm=p%mass(l)*abs(w(k,c))
               z%mass(i,th)=z%mass(i,th)+dm
               z%mom(i,th)=z%mom(i,th)+p%v(c,l)*dm
            end do
         end do
      end do
!$omp end do
!$omp end parallel
      z%weight=z%mass(:,1)
      do th=2,z%threads
         z%weight=z%weight+z%mass(:,th)
         z%mom(:,1)=z%mom(:,1)+z%mom(:,th)
      end do
      minmass=minval(z%weight,mask=op%alpha>0)
      missing=count(z%weight<1.e-8_dp.and.op%alpha>0)
      ! Unsampled faces retain the last projected value. Never use the raw
      ! transfer inside the disk as an independent degree of freedom.
      where(z%weight>=1.e-8_dp) z%u=z%mom(:,1)/max(z%weight,1.e-8_dp)
      where(op%alpha<=0) z%u=0
      ! The FLIP/PIC transfer is the adjoint of the wet B-spline scatter.
      ! Covered faces carry the prescribed stationary-solid momentum. Virtual
      ! velocities belong only to the stress stencil, with E^T force return.
      z%old=z%u
   end subroutine

   subroutine viscous(g,op,p,z,dt,re,peak,power)
      type(disk_field),intent(in) :: g
      type(ce_system),intent(inout) :: op
      type(particles),intent(in) :: p
      type(grid_work),intent(inout) :: z
      real(dp),intent(in) :: dt,re
      real(dp),intent(out) :: peak,power
      integer :: l,th,k,i,j,ix(9,2),nx,ny
      real(dp) :: inv,scale,xx,xz,zz,du,dv,vol,w(9,2),dx(9,2),dz(9,2),loss
      nx=g%nx
      ny=g%ny
      inv=1/g%h
      scale=dt*inv*inv/re
      call outer_ce(g,z%u)
      call extend_ce(op,z%u,z%new)
      z%mom=0
      loss=0
!$omp parallel private(th,l,ix,w,dx,dz,k,i,j,xx,xz,zz,du,dv,vol) reduction(+:loss)
      th=1
!$    th=omp_get_thread_num()+1
!$omp do schedule(static)
      do l=1,p%number
         call basis(p%x(:,l),inv,nx,ny,ix,w,dx,dz)
         xx=0
         xz=0
         zz=0
         do k=1,9
            du=z%new(ix(k,1))
            dv=z%new(ix(k,2))
            xx=xx+du*dx(k,1)
            zz=zz+dv*dz(k,2)
            xz=xz+du*dz(k,1)+dv*dx(k,2)
         end do
         vol=p%mass(l)
         loss=loss+vol*(2*xx*xx+2*zz*zz+xz*xz)
         xx=2*vol*xx
         zz=2*vol*zz
         xz=vol*xz
         do k=1,9
            i=ix(k,1)
            j=ix(k,2)
            z%mom(i,th)=z%mom(i,th)-xx*dx(k,1)-xz*dz(k,1)
            z%mom(j,th)=z%mom(j,th)-xz*dx(k,2)-zz*dz(k,2)
         end do
      end do
!$omp end do
!$omp end parallel
      power=loss/(4*re)
      do th=2,z%threads
         z%mom(:,1)=z%mom(:,1)+z%mom(:,th)
      end do
      call return_forces(op,z%mom(:,1))
      ! Bound the inverse lumped mass on weakly supported stencils. The
      ! floor is in single-particle units (four particles per full cell).
      z%mom(:,1)=scale*z%mom(:,1)/max(z%weight,.25_dp)
      where(op%alpha<=0) z%mom(:,1)=0
      peak=maxval(abs(z%mom(:,1)))
      z%u=z%u+z%mom(:,1)
      call outer_ce(g,z%u)
   end subroutine

   subroutine gather_move(g,s,co,p,z,dt,pic,guards,direct)
      logical,intent(in) :: direct
      type(disk_field),intent(in) :: g
      type(disk_stream),intent(in) :: s
      real(dp),intent(in) :: co(:,0:),dt,pic
      type(particles),intent(inout) :: p
      type(grid_work),intent(in) :: z
      integer,intent(out) :: guards
      integer :: l,k,c,ix(9,2),i,nx,ny,guard,m
      real(dp) :: inv,x(2),a,b,w(9,2),dx(9,2),dz(9,2)
      nx=g%nx
      ny=g%ny
      inv=1/g%h
      guards=0
!$omp parallel do schedule(static) private(l,k,c,ix,i,x,a,b,w,dx,dz,guard) reduction(+:guards)
      do l=1,p%number
         x=p%x(:,l)
         ! Leave the velocity at a moving point distinct from the RK3 transport query.
         call basis(x,inv,nx,ny,ix,w,dx,dz)
         do c=1,2
            a=0
            b=0
            do k=1,9
               i=ix(k,c)
               a=a+w(k,c)*z%old(i)
               b=b+w(k,c)*z%new(i)
            end do
            p%v(c,l)=b+(1-pic)*(p%v(c,l)-a)
         end do
         if(x(1)<3*g%h) p%v(:,l)=[1._dp,0._dp]
         call ce_move(g,s,co,x,dt,guard,direct)
         guards=guards+guard
         p%x(:,l)=x
      end do
!$omp end parallel do
      m=p%number
      l=1
      do while(l<=m)
         if(p%x(1,l)>=nx*g%h) then
            p%departed=p%departed+p%mass(l)
            p%x(:,l)=p%x(:,m)
            p%v(:,l)=p%v(:,m)
            p%mass(l)=p%mass(m)
            p%tag(l)=p%tag(m)
            p%exited=p%exited+1
            m=m-1
         else
            l=l+1
         end if
      end do
      p%number=m
   end subroutine

   subroutine arrivals(g,p,t)
      type(disk_field),intent(in) :: g
      type(particles),intent(inout) :: p
      real(dp),intent(in) :: t
      integer :: j,m
      do while(t>=p%next_entry)
         if(p%number+2*g%ny>size(p%mass)) error stop 'Particle buffer full'
         do j=0,2*g%ny-1
            m=p%number+j+1
            p%tag(m)=(j+.5_dp)*.5_dp*g%h
            p%x(:,m)=[t-p%next_entry,p%tag(m)]
            p%v(:,m)=[1._dp,0._dp]
            p%mass(m)=1
         end do
         p%number=p%number+2*g%ny
         p%born=p%born+2*g%ny
         p%next_entry=p%next_entry+.5_dp*g%h
      end do
   end subroutine

   subroutine coverage(g,p,z,split,empty,wet)
      type(disk_field),intent(in) :: g
      type(particles),intent(inout) :: p
      type(grid_work),intent(inout) :: z
      logical,intent(in) :: split
      integer,intent(out) :: empty,wet
      integer :: i,j,l,ii,jj,k,m,ix,iz,n
      real(dp) :: inv,best,loc(2)
      z%hits=0
      z%donor=0
      inv=1/g%h
      do l=1,p%number
         i=min(g%nx-1,int(p%x(1,l)*inv))
         j=min(g%ny-1,int(p%x(2,l)*inv))
         z%hits(i,j)=z%hits(i,j)+1
         k=z%donor(i,j)
         if(k==0) then
            z%donor(i,j)=l
         else if(p%mass(l)>p%mass(k)) then
            z%donor(i,j)=l
         end if
      end do
      empty=0
      wet=0
      do j=0,g%ny-1
         do i=0,g%nx-1
            if(min(g%au(i,j),g%au(i+1,j),g%av(i,j),g%av(i,j+1))<1._dp) cycle
            wet=wet+1
            if(z%hits(i,j)>0) cycle
            empty=empty+1
            if(.not.split) cycle
            ! Local conservative splitting only for completely empty fluid
            ! cells. Children inherit velocity and dye, halving donor mass.
            best=0
            k=0
            ix=0
            iz=0
            do jj=max(0,j-1),min(g%ny-1,j+1)
               do ii=max(0,i-1),min(g%nx-1,i+1)
                  n=z%donor(ii,jj)
                  if(n==0.or.z%hits(ii,jj)<3) cycle
                  if(p%mass(n)*z%hits(ii,jj)>best) then
                     k=n
                     ix=ii
                     iz=jj
                     best=p%mass(n)*z%hits(ii,jj)
                  end if
               end do
            end do
            if(k==0) cycle
            if(p%mass(k)<.125_dp) cycle
            loc=g%h*([i,j]+.5_dp)
            if(sum((loc-g%center)**2)<=(g%radius+.05_dp*g%h)**2) cycle
            m=p%number+1
            if(m>size(p%mass)) error stop 'Split buffer full'
            p%mass(k)=.5_dp*p%mass(k)
            p%mass(m)=p%mass(k)
            p%v(:,m)=p%v(:,k)
            p%tag(m)=p%tag(k)
            p%x(:,m)=loc
            z%donor(ix,iz)=0
            p%inserted=p%inserted+1
            p%number=m
         end do
      end do
   end subroutine

   pure function particle_probe(g,p) result(wp)
      ! Local material-point G2P velocity at the prescribed centreline probe.
      type(disk_field),intent(in) :: g
      type(particles),intent(in) :: p
      real(dp) :: wp,weight,q(2),b(2),total
      integer :: l
      wp=0
      total=0
      do l=1,p%number
         if(abs(p%x(1,l)-7._dp)>1.5_dp*g%h) cycle
         q=abs(p%x(:,l)-[7._dp,5._dp])/g%h
         if(maxval(q)>=1.5_dp) cycle
         b=merge(.75_dp-q*q,.5_dp*(1.5_dp-q)**2,q<.5_dp)
         weight=b(1)*b(2)*p%mass(l)
         wp=wp+p%v(2,l)*weight
         total=total+weight
      end do
      if(total>0) wp=wp/total
      if(total<=0) wp=huge(1._dp)
   end function
end module
