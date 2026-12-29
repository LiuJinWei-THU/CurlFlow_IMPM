! Fixed disk geometry for the frozen (Fig. 9) and dynamic (Fig. 19) channels.
module disk_grid
   use mac_grid, only: dp
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: disk_field,make_disk,closest_wall,init_geometry,disk_divergence

   type :: disk_field
      integer :: nx,ny,nseg,iterations
      logical :: horizontal=.false.
      real(dp) :: h,center(2),radius,speed,div_before,div_after
      ! au and av are the fluid fractions of the vertical and horizontal faces.
      real(dp), allocatable :: u(:,:),v(:,:),au(:,:),av(:,:),phi(:,:)
      ! Each segment is oriented counterclockwise (fluid on its right).
      real(dp), allocatable :: p1(:,:),p2(:,:)
      ! Only the unsteady channel caches a pressure factor between substeps.
      integer, allocatable :: pressure_id(:,:)
      real(dp), allocatable :: factor(:,:)
   end type
contains
   subroutine make_disk(g,nx,ny,h,center,radius,speed,tol)
      type(disk_field), intent(out) :: g
      integer, intent(in) :: nx,ny
      real(dp), intent(in) :: h,center(2),radius,speed,tol
      call init_geometry(g,nx,ny,h,center,radius,speed,tol)
      g%u=0
      g%v=merge(speed,0._dp,g%av>0)
      call project_disk(g,tol)
   end subroutine

   subroutine init_geometry(g,nx,ny,h,center,radius,speed,tol)
      type(disk_field), intent(out) :: g
      integer, intent(in) :: nx,ny
      real(dp), intent(in) :: h,center(2),radius,speed,tol
      integer :: i,j
      if (.not.all(ieee_is_finite([h,center,radius,speed,tol]))) error stop 'Non-finite disk input'
      if (min(nx,ny)<2 .or. min(h,radius,tol)<=0) error stop 'Invalid disk parameters'
      if (minval([center,h*[nx,ny]-center])<=radius) error stop 'Disk must lie inside channel'
      g%nx=nx
      g%ny=ny
      g%h=h
      g%center=center
      g%radius=radius
      g%speed=speed
      allocate(g%u(0:nx,0:ny-1),g%v(0:nx-1,0:ny),g%phi(0:nx,0:ny))
      allocate(g%au(0:nx,0:ny-1),g%av(0:nx-1,0:ny))
      do j=0,ny
         do i=0,nx
            g%phi(i,j)=norm2(h*[i,j]-center)-radius
         end do
      end do
      ! In particular, the two sides of the default disk touch grid vertices.
      where (abs(g%phi)<=64*epsilon(h)*max(nx,ny)*h) g%phi=0
      g%au=open_fraction(g%phi(:,0:ny-1),g%phi(:,1:ny))
      g%av=open_fraction(g%phi(0:nx-1,:),g%phi(1:nx,:))
      call build_segments(g)
   end subroutine

   elemental real(dp) function open_fraction(a,b) result(f)
      real(dp), intent(in) :: a,b
      if (max(a,b)<=0) then
         f=0
      else if (min(a,b)>=0) then
         f=1
      else
         f=max(a,b)/abs(b-a)
      end if
   end function

   ! Marching squares with the same linearly interpolated zeros used for fluxes.
   subroutine build_segments(g)
      type(disk_field), intent(inout) :: g
      integer :: i,j,n,k
      real(dp) :: a(2,2*(g%nx+g%ny)),b(2,2*(g%nx+g%ny)),cut(2,4),edge(2)
      logical :: bl,br,tl,tr
      n=0
      do j=0,g%ny-1
         do i=0,g%nx-1
            bl=g%phi(i,j)>0
            br=g%phi(i+1,j)>0
            tl=g%phi(i,j+1)>0
            tr=g%phi(i+1,j+1)>0
            k=0
            if (bl.neqv.br) call crossing(i,j,1,0,bl,g%av(i,j))
            if (tl.neqv.tr) call crossing(i,j+1,1,0,tl,g%av(i,j+1))
            if (bl.neqv.tl) call crossing(i,j,0,1,bl,g%au(i,j))
            if (br.neqv.tr) call crossing(i+1,j,0,1,br,g%au(i+1,j))
            if (k==0) cycle
            if (k/=2) error stop 'Ambiguous disk cell'
            edge=cut(:,2)-cut(:,1)
            if (norm2(edge)<=64*epsilon(g%h)*g%h) cycle
            ! At most two crossings on each interior grid line for one disk.
            n=n+1
            if (dot_product([edge(2),-edge(1)],cut(:,1)-g%center)>0) then
               a(:,n)=cut(:,1)
               b(:,n)=cut(:,2)
            else
               a(:,n)=cut(:,2)
               b(:,n)=cut(:,1)
            end if
         end do
      end do
      if (n<3) error stop 'Disk not resolved by vertex level set'
      g%nseg=n
      g%p1=a(:,:n)
      g%p2=b(:,:n)
   contains
      subroutine crossing(x,y,dx,dy,first_open,f)
         integer, intent(in) :: x,y,dx,dy
         logical, intent(in) :: first_open
         real(dp), intent(in) :: f
         k=k+1
         cut(:,k)=g%h*([x,y]+merge(f,1-f,first_open)*[dx,dy])
      end subroutine
   end subroutine

   ! For a segment interior, D cp = t t^T. In a vertex's exterior cone the
   ! closest point is constant. At an exact corner use the latter one-sided value.
   pure subroutine closest_wall(g,x,cp,normal,jac,dist)
      type(disk_field), intent(in) :: g
      real(dp), intent(in) :: x(2)
      real(dp), intent(out) :: cp(2),normal(2),jac(2,2),dist
      real(dp) :: edge(2),candidate(2),a,d2,best,eps
      integer :: k
      logical :: vertex
      best=huge(1._dp)
      eps=64*epsilon(g%h)*max(g%nx,g%ny)*g%h
      do k=1,g%nseg
         edge=g%p2(:,k)-g%p1(:,k)
         a=dot_product(x-g%p1(:,k),edge)/dot_product(edge,edge)
         candidate=g%p1(:,k)+min(1._dp,max(0._dp,a))*edge
         d2=sum((x-candidate)**2)
         if (d2>=best) cycle
         best=d2
         cp=candidate
         normal=[edge(2),-edge(1)]/norm2(edge)
         vertex=(a<=0 .or. a>=1)
      end do
      dist=sign(sqrt(best),dot_product(x-cp,normal))
      if (abs(dist)<=eps) dist=0
      if (vertex) then
         jac=0
         if (abs(dist)>eps) then
            normal=(x-cp)/dist
         else
            normal=(cp-g%center)/norm2(cp-g%center)
         end if
      else
         jac(:,1)=[normal(2)**2,-normal(1)*normal(2)]
         jac(:,2)=[jac(2,1),normal(1)**2]
      end if
   end subroutine

   ! Integrated outward flux divided by h^2. No flux through the stationary cut.
   subroutine disk_divergence(g,div)
      type(disk_field), intent(in) :: g
      real(dp), intent(out) :: div(0:,0:)
      integer :: i,j
      do j=0,g%ny-1
         do i=0,g%nx-1
            div(i,j)=(g%au(i+1,j)*g%u(i+1,j)-g%au(i,j)*g%u(i,j) &
                 +g%av(i,j+1)*g%v(i,j+1)-g%av(i,j)*g%v(i,j))/g%h
         end do
      end do
   end subroutine

   ! Each interior face contributes theta * (p_i - p_j) to the pressure
   ! operator. All four exterior velocities are prescribed, including the exit.
   subroutine disk_matrix(g,p,ap)
      type(disk_field), intent(in) :: g
      real(dp), intent(in) :: p(0:,0:)
      real(dp), intent(out) :: ap(0:,0:)
      integer :: i,j
      real(dp) :: jump
      ap=0
      do j=0,g%ny-1
         do i=1,g%nx-1
            jump=g%au(i,j)*(p(i,j)-p(i-1,j))
            ap(i,j)=ap(i,j)+jump
            ap(i-1,j)=ap(i-1,j)-jump
         end do
      end do
      do j=1,g%ny-1
         do i=0,g%nx-1
            jump=g%av(i,j)*(p(i,j)-p(i,j-1))
            ap(i,j)=ap(i,j)+jump
            ap(i,j-1)=ap(i,j-1)-jump
         end do
      end do
   end subroutine

   subroutine project_disk(g,tol)
      type(disk_field), intent(inout) :: g
      real(dp), intent(in) :: tol
      real(dp), allocatable :: p(:,:),r(:,:),d(:,:),ad(:,:)
      logical, allocatable :: active(:,:)
      real(dp) :: rr,rr_new,denom,alpha
      integer :: nx,ny,n
      nx=g%nx
      ny=g%ny
      allocate(p(0:nx-1,0:ny-1),r(0:nx-1,0:ny-1),d(0:nx-1,0:ny-1),ad(0:nx-1,0:ny-1))
      active=g%au(0:nx-1,:)+g%au(1:nx,:)+g%av(:,0:ny-1)+g%av(:,1:ny)>0
      n=count(active)
      call disk_divergence(g,r)
      g%div_before=maxval(abs(r))
      ! p here denotes dt * pressure / (rho*h). Its jump is a velocity.
      r=-g%h*r
      where (active) r=r-sum(r)/n
      p=0
      d=r
      rr=sum(r*r)
      g%iterations=0
      do while (maxval(abs(r))>0.5_dp*g%h*tol)
         if (g%iterations>=2*n) error stop 'Disk CG did not converge'
         call disk_matrix(g,d,ad)
         denom=sum(d*ad)
         if (denom<=0) error stop 'Disk CG breakdown'
         alpha=rr/denom
         p=p+alpha*d
         r=r-alpha*ad
         where (active) r=r-sum(r)/n
         rr_new=sum(r*r)
         d=r+(rr_new/rr)*d
         rr=rr_new
         g%iterations=g%iterations+1
      end do
      ! Weight flux, not velocity. The correction on a partially open face
      ! uses the full pressure jump, just as on a completely open face.
      where (g%au(1:nx-1,:)>0) g%u(1:nx-1,:)=g%u(1:nx-1,:)-(p(1:nx-1,:)-p(0:nx-2,:))
      where (g%av(:,1:ny-1)>0) g%v(:,1:ny-1)=g%v(:,1:ny-1)-(p(:,1:ny-1)-p(:,0:ny-2))
      call disk_divergence(g,r)
      g%div_after=maxval(abs(r))
      if (.not.all(ieee_is_finite(r)) .or. g%div_after>tol) error stop 'Cut-cell divergence check failed'
   end subroutine
end module
