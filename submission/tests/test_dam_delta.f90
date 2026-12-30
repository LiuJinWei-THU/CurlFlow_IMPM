program test_dam_delta
  use dam_delta
  implicit none
  real(8) :: x(2,16),y(2,16),g(2,16),w(2,16),q,qp,qm,b,original,step
  integer :: i,j,k,n
  k=0
  do j=0,3
    do i=0,3
      k=k+1
      x(:,k)=[i+0.5d0,j+0.5d0]/2
    end do
  end do
  call shift_once(2,2,0.25d0,x,.05d0,y,q,b,n)
  if(q/=0.or.b/=0.or.n/=0.or.any(x/=y)) error stop 'delta: uniform mass and wall integrals'
  x(1,6)=.28d0
  x(2,6)=.32d0
  call excess_gradient(2,2,.25d0,x,original,g)
  step=1.d-6
  do k=1,16
    do i=1,2
      y=x; y(i,k)=x(i,k)+step
      call excess_gradient(2,2,.25d0,y,qp,w)
      y(i,k)=x(i,k)-step
      call excess_gradient(2,2,.25d0,y,qm,w)
      if(abs((qp-qm)/(2*step)-g(i,k))>2.d-8) error stop 'delta: gradient'
    end do
  end do
  call shift_once(2,2,.25d0,x,.05d0,y,q,b,n)
  if(n/=0.or.maxval(abs(y-x+g*original/sum(g*g)))>1.d-12) error stop 'delta: single Newton step'
  call excess_gradient(2,2,.25d0,y,qp,w)
  if(qp>=original.or.original<=0) error stop 'delta: no reduction'
  x(1,1)=.02d0
  x(1,5)=.02d0
  x(1,9)=.02d0
  x(1,13)=.02d0
  call shift_once(2,2,.25d0,x,.49d0,y,q,b,n)
  if(n<1.or.any(y<min(x,.49d0)).or.any(y>max(x,1.51d0))) error stop 'delta: wall protection'
  x(1,:)=.6d0; x(2,:)=.7d0
  call shift_once(2,2,.25d0,x,.05d0,y,q,b,n)
  call excess_gradient(2,2,.25d0,y,qp,w)
  if(qp<=q) error stop 'delta: expected uphill trial for this synthetic cluster'
  original=b
  call shift_once(2,2,.25d0,x,.05d0,y,q,b,n,.true.)
  call excess_gradient(2,2,.25d0,y,qp,w)
  if(qp>q.or.b/=original/2) error stop 'delta: optional descent check'
  print *, 'PASS delta area, gradient, Newton step, wall clearance and optional descent'
end program
