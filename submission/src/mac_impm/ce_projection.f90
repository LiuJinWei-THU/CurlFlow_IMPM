! Fixed-geometry cut-cell MAC projection with a pressure outlet and a
! tangential constraint. The original Fig. 19 pressure solver is unchanged.
module ce_projection
   use mac_grid, only: dp
   use disk_grid, only: disk_field,init_geometry,disk_divergence
   use ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: ce_system,init_ce,project_ce,extend_ce,return_forces,fit_ce,outer_ce,read_grid
   type :: sparse_map
      integer :: rows
      integer, allocatable :: ptr(:),id(:)
      real(dp), allocatable :: weight(:)
   end type
   type :: ce_system
      integer :: cells,nu,nfaces,nfit
      integer, allocatable :: perm(:),ptr(:),row(:),ghost(:)
      real(dp),allocatable :: lower(:),dinv(:),alpha(:),rhs(:),work(:),scratch(:),trace(:),div(:,:)
      type(sparse_map) :: tangent,fit,extension
   end type
contains
   subroutine read_map(fd,m)
      integer,intent(in) :: fd
      type(sparse_map),intent(out) :: m
      integer :: nnz
      read(fd) m%rows,nnz
      allocate(m%ptr(m%rows+1),m%id(nnz),m%weight(nnz))
      read(fd) m%ptr,m%id,m%weight
      if (m%ptr(1)/=1.or.m%ptr(m%rows+1)/=nnz+1) error stop 'CE map pointers'
   end subroutine

   subroutine apply(m,x,y)
      type(sparse_map),intent(in) :: m
      real(dp),intent(in) :: x(:)
      real(dp),intent(out) :: y(:)
      integer :: i,j
      real(dp) :: val
      do i=1,m%rows
         val=0
         do j=m%ptr(i),m%ptr(i+1)-1
            val=val+m%weight(j)*x(m%id(j))
         end do
         y(i)=val
      end do
   end subroutine

   subroutine init_ce(folder,ny,g,op)
      character(*),intent(in) :: folder
      integer,intent(in) :: ny
      type(disk_field),intent(out) :: g
      type(ce_system),intent(out) :: op
      integer :: fd,version,n,nz,ng,nfile,nf
      call init_geometry(g,2*ny,ny,10._dp/ny,[5.5_dp,5._dp],.5_dp,1._dp,1.e-11_dp)
      g%horizontal=.true.
      g%u=merge(1._dp,0._dp,g%au>0)
      g%v=0
      op%cells=2*ny*ny
      op%nu=size(g%u)
      open(newunit=fd,file=trim(folder)//'/operator.bin',access='stream',form='unformatted',status='old',action='read')
      read(fd) version,nfile,n,nz,nf,ng
      if(version/=1403.or.nfile/=ny.or.nf/=op%nu+size(g%v)) error stop 'Mismatched CE operator'
      op%nfaces=nf
      allocate(op%alpha(nf),op%perm(n),op%ptr(n+1),op%row(nz),op%lower(nz),op%dinv(n),op%ghost(ng))
      allocate(op%rhs(n),op%work(n),op%div(0:g%nx-1,0:ny-1),op%trace(n-op%cells))
      read(fd) op%alpha,op%perm,op%ptr,op%row,op%lower,op%dinv,op%ghost
      call read_map(fd,op%tangent)
      call read_map(fd,op%fit)
      call read_map(fd,op%extension)
      close(fd)
      op%nfit=op%fit%rows/3
      allocate(op%scratch(max(ng,3*op%nfit)))
      if(op%extension%rows/=ng.or.op%tangent%rows/=n-op%cells.or.op%nfit/=3*op%tangent%rows) &
         error stop 'CE operator row count'
      if(maxval(abs(op%alpha(:op%nu)-reshape(g%au,[op%nu])))>1.e-11_dp.or. &
         maxval(abs(op%alpha(op%nu+1:)-reshape(g%av,[nf-op%nu])))>1.e-11_dp) error stop 'CE geometry'
   end subroutine

   subroutine read_grid(g,u)
      type(disk_field),intent(in) :: g
      real(dp),intent(out) :: u(:)
      u(:size(g%u))=reshape(g%u,[size(g%u)])
      u(size(g%u)+1:)=reshape(g%v,[size(g%v)])
   end subroutine

   subroutine extend_ce(op,u,v)
      type(ce_system),intent(inout) :: op
      real(dp),intent(in) :: u(:)
      real(dp),intent(out) :: v(:)
      call apply(op%extension,u,op%scratch)
      v=u
      v(op%ghost)=op%scratch(:size(op%ghost))
   end subroutine

   subroutine return_forces(op,f)
      ! Virtual work on the ghost stencil: delta(Eu)^T f = delta(u)^T E^T f.
      type(ce_system),intent(inout) :: op
      real(dp),intent(inout) :: f(:)
      integer :: k,l,i
      op%scratch(:size(op%ghost))=f(op%ghost)
      f(op%ghost)=0
      associate(m=>op%extension)
         do k=1,m%rows
            do l=m%ptr(k),m%ptr(k+1)-1
               i=m%id(l)
               f(i)=f(i)+m%weight(l)*op%scratch(k)
            end do
         end do
      end associate
   end subroutine

   subroutine fit_ce(op,u,co)
      type(ce_system),intent(inout) :: op
      real(dp),intent(in) :: u(:)
      real(dp),intent(out) :: co(:,:)
      call apply(op%fit,u,op%scratch)
      co=reshape(op%scratch(:3*op%nfit),shape(co))
   end subroutine

   subroutine outer_ce(g,u)
      ! Three layers of Dirichlet inflow and extrapolated outflow in
      ! the predictor. At the outlet the pressure correction can adjust flux.
      type(disk_field),intent(in) :: g
      real(dp),intent(inout) :: u(:)
      integer :: nx,j,k
      nx=g%nx
      do j=0,g%ny-1
         k=j*(nx+1)+1
         u(k:k+2)=1
         u(k+nx-2:k+nx)=u(k+nx-3)
      end do
      do j=1,g%ny-1
         k=size(g%u)+j*nx+1
         u(k:k+2)=0
         u(k+nx-3:k+nx-1)=u(k+nx-4)
      end do
      u(size(g%u)+1:size(g%u)+nx)=0
      u(size(u)-nx+1:)=0
   end subroutine

   subroutine ldl_solve(op)
      type(ce_system),intent(inout) :: op
      integer :: j,k,n
      real(dp) :: x
      associate(b=>op%rhs,p=>op%perm,z=>op%work,l=>op%lower,id=>op%row,ptr=>op%ptr)
         n=size(b)
         z(p)=b
         do j=1,n
            x=z(j)
            ! First entry of every column is the unit diagonal.
            do k=ptr(j)+1,ptr(j+1)-1
               z(id(k))=z(id(k))-l(k)*x
            end do
            z(j)=x*op%dinv(j)
         end do
         do j=n,1,-1
            x=z(j)
            do k=ptr(j)+1,ptr(j+1)-1
               x=x-l(k)*z(id(k))
            end do
            z(j)=x
         end do
         b=z(p)
      end associate
   end subroutine

   subroutine project_ce(g,op,u,slip_before,slip_after,reaction)
      type(disk_field),intent(inout) :: g
      type(ce_system),intent(inout) :: op
      real(dp),intent(inout) :: u(:)
      real(dp),intent(out) :: slip_before,slip_after,reaction(2)
      integer :: nx,ny,n,i,j,k,l,f,it
      real(dp) :: val
      nx=g%nx
      ny=g%ny
      n=op%cells
      where(op%alpha<=0) u=0
      reaction=0
      do it=1,3
         g%u=reshape(u(:op%nu),shape(g%u))
         g%v=reshape(u(op%nu+1:),shape(g%v))
         call disk_divergence(g,op%div)
         call apply(op%tangent,u,op%trace)
         slip_after=maxval(abs(op%trace))
         g%div_after=maxval(abs(op%div))
         if (it==1) then
            slip_before=slip_after
            g%div_before=g%div_after
         end if
         if(.not.ieee_is_finite(g%div_after+slip_after)) error stop 'Nonfinite CE divergence'
         if(g%div_after<2.e-10_dp.and.slip_after<1.e-11_dp) exit
         if(it==3) error stop 'CE pressure or wall constraint failed'
         ! B includes only the open part of each face. Solve (Q W^-1 Q^T) l = Q u*,
         ! Q = [B; J_t]. Fixed cylinder and both horizontal walls carry no flux.
         op%rhs(:n)=g%h*reshape(op%div,[n])
         op%rhs(n+1:)=op%trace
         call ldl_solve(op)
         do j=0,ny-1
            do i=1,nx-1
               k=j*nx+i
               f=j*(nx+1)+1+i
               if (op%alpha(f)>0) u(f)=u(f)+op%rhs(k+1)-op%rhs(k)
            end do
            f=(j+1)*(nx+1)
            u(f)=u(f)-2*op%rhs((j+1)*nx)
         end do
         do j=1,ny-1
            do i=1,nx
               k=j*nx+i
               f=op%nu+k
               if(op%alpha(f)>0) u(f)=u(f)+op%rhs(k)-op%rhs(k-nx)
            end do
         end do
         associate(m=>op%tangent)
            do j=1,m%rows
               do l=m%ptr(j),m%ptr(j+1)-1
                  f=m%id(l)
                  val=m%weight(l)*op%rhs(n+j)
                  u(f)=u(f)-val/op%alpha(f)
                  i=merge(1,2,f<=op%nu)
                  reaction(i)=reaction(i)+val
               end do
            end do
         end associate
      end do
      g%iterations=it-1
   end subroutine
end module
