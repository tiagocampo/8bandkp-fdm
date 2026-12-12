! Sparse diagnostic preview: square full-cell Q1 model, inherited fixed eps_zz.
! Production sources and Hamiltonian builders do not import this module.
module strain_q1_kernel
  use definitions, only: dp
  use linalg, only: pardiso_real
  use sparse_matrices, only: csr_matrix, csr_build_from_coo
  use, intrinsic :: iso_c_binding, only: c_intptr_t
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: solve_q1
contains
  subroutine B_matrix(h, xi, eta, B)
    real(dp), intent(in) :: h, xi, eta
    real(dp), intent(out) :: B(3,8)
    real(dp) :: gx(4), gy(4)
    gx=.5_dp/h*[-(1-eta),1-eta,1+eta,-(1+eta)]
    gy=.5_dp/h*[-(1-xi),-(1+xi),1+xi,1-xi]
    B=0
    B(1,1:4)=gx; B(2,5:8)=gy
    B(3,1:4)=gy; B(3,5:8)=gx
  end subroutine

  subroutine solve_q1(n,h,fields,boundary,u,eps,K0,rhs0,solve_error,release_error)
    integer, intent(in) :: n,boundary ! 1: all-perimeter clamp, 2: free KKT gauge
    real(dp), intent(in) :: h,fields(:,:) ! (n*n,4): C11,C12,C44,eps_zz
    real(dp), allocatable, intent(out) :: u(:),eps(:,:),rhs0(:)
    type(csr_matrix), intent(out) :: K0
    integer, intent(out) :: solve_error,release_error
    integer :: nodes,nd,m,i,j,cell,bl,dof(8),vtx(4),a,b,g1,g2,t,nnz,pos
    integer, allocatable :: ia(:),ja(:),perm(:)
    integer :: iparm(64)
    integer(c_intptr_t) :: pt(64)
    real(dp), allocatable :: rhs(:),ans(:),csr(:),q(:,:)
    complex(dp), allocatable :: values(:)
    integer, allocatable :: rows(:),cols(:)
    logical, allocatable :: fixed(:)
    integer :: capacity,used
    type(csr_matrix) :: constrained
    real(dp) :: D(3,3),s0(3),Bmat(3,8),local(8,8),load(8),gauss(2),rot_norm
    if(n<1.or.n>128.or.h<=0.or..not.ieee_is_finite(h)) error stop 'Q1 preview: invalid/capped square grid'
    if(size(fields,1)/=n*n.or.size(fields,2)/=4) error stop 'Q1 preview: invalid field shape'
    if(.not.all(ieee_is_finite(fields))) error stop 'Q1 preview: nonfinite fields'
    if(any(fields(:,1)<=abs(fields(:,2))).or.any(fields(:,3)<=0)) error stop 'Q1 preview: unstable in-plane C'
    if(boundary/=1.and.boundary/=2) error stop 'Q1 preview: unknown boundary'
    nodes=(n+1)**2; nd=2*nodes; m=nd
    if(boundary==2) m=nd+3
    ! COO/CSR storage scales with cells and three gauge columns, never nd*nd.
    capacity=64*n*n+6*nd+m;used=0
    allocate(rows(capacity),cols(capacity),values(capacity),fixed(nd))
    allocate(rhs(m),ans(m),rhs0(nd),u(nd),eps(3,n*n))
    rhs=0;ans=0;fixed=.false.
    gauss=[-1/sqrt(3._dp),1/sqrt(3._dp)]
    do j=0,n-1
      do i=0,n-1
        cell=i+1+n*j;bl=i+1+(n+1)*j
        vtx=[bl,bl+1,bl+n+2,bl+n+1];dof=[vtx,nodes+vtx]
        D=0
        D(1,1)=fields(cell,1);D(2,2)=fields(cell,1)
        D(1,2)=fields(cell,2);D(2,1)=fields(cell,2);D(3,3)=fields(cell,3)
        s0=[fields(cell,2)*fields(cell,4),fields(cell,2)*fields(cell,4),0._dp]
        local=0;load=0
        do g1=1,2
          do g2=1,2
            call B_matrix(h,gauss(g1),gauss(g2),Bmat)
            local=local+(h*h/4)*matmul(transpose(Bmat),matmul(D,Bmat))
            load=load-(h*h/4)*matmul(transpose(Bmat),s0)
          end do
        end do
        do a=1,8
          rhs(dof(a))=rhs(dof(a))+load(a)
          do b=1,8
            call push(dof(a),dof(b),local(a,b))
          end do
        end do
      end do
    end do
    call csr_build_from_coo(K0,nd,nd,used,rows(:used),cols(:used),values(:used))
    rhs0=rhs(1:nd)
    if(boundary==1) then
      do j=0,n
        do i=0,n
          if(i/=0.and.i/=n.and.j/=0.and.j/=n) cycle
          bl=i+1+(n+1)*j
          do t=0,1
            a=bl+t*nodes
            fixed(a)=.true.;rhs(a)=0
          end do
        end do
      end do
    else
      allocate(q(nd,3));q=0
      q(1:nodes,1)=1/sqrt(real(nodes,dp));q(nodes+1:nd,2)=1/sqrt(real(nodes,dp))
      do j=0,n
        do i=0,n
          bl=i+1+(n+1)*j
          q(bl,3)=-(real(j,dp)-n*.5_dp)*h
          q(nodes+bl,3)=(real(i,dp)-n*.5_dp)*h
        end do
      end do
      rot_norm=sqrt(sum(q(:,3)**2));q(:,3)=q(:,3)/rot_norm
      do i=1,nd
        do t=1,3
          call push(i,nd+t,q(i,t))
          call push(nd+t,i,q(i,t))
        end do
      end do
      deallocate(q)
    end if
    ! Filter explicit Dirichlet rows/columns; keep raw K0 unchanged.
    pos=0
    do i=1,used
      if(rows(i)<=nd) then
        if(fixed(rows(i))) cycle
      end if
      if(cols(i)<=nd) then
        if(fixed(cols(i))) cycle
      end if
      pos=pos+1;rows(pos)=rows(i);cols(pos)=cols(i);values(pos)=values(i)
    end do
    used=pos
    do i=1,m
      if(i<=nd) then
        if(fixed(i)) then
          call push(i,i,1._dp)
          cycle
        end if
      end if
      call push(i,i,0._dp) ! explicit diagonals including KKT zeros
    end do
    call csr_build_from_coo(constrained,m,m,used,rows(:used),cols(:used),values(:used))
    ia=constrained%rowptr;ja=constrained%colind;csr=real(constrained%values,dp)
    allocate(perm(m));perm=0
    pt=0;iparm=0
    iparm(1)=1;iparm(2)=2;iparm(8)=10;iparm(10)=13
    iparm(11)=1;iparm(13)=1;iparm(21)=1;iparm(24)=2;iparm(25)=0
    call pardiso_real(pt,1,1,11,13,m,csr,ia,ja,perm,1,iparm,0,rhs,ans,solve_error)
    call pardiso_real(pt,1,1,11,-1,m,csr,ia,ja,perm,1,iparm,0,rhs,ans,release_error)
    if(solve_error/=0.or.release_error/=0) return
    u=ans(1:nd)
    if(.not.all(ieee_is_finite(u))) error stop 'Q1 preview: nonfinite solve'
    do j=0,n-1
      do i=0,n-1
        cell=i+1+n*j;bl=i+1+(n+1)*j
        vtx=[bl,bl+1,bl+n+2,bl+n+1];dof=[vtx,nodes+vtx]
        call B_matrix(h,0._dp,0._dp,Bmat)
        eps(:,cell)=matmul(Bmat,u(dof))
        eps(3,cell)=eps(3,cell)*.5_dp ! engineering gamma -> tensor eps_xy
      end do
    end do
  contains
    subroutine push(row,col,value)
      integer,intent(in) :: row,col
      real(dp),intent(in) :: value
      if(used>=capacity) error stop 'Q1 sparse: COO capacity exceeded'
      used=used+1;rows(used)=row;cols(used)=col;values(used)=cmplx(value,0._dp,dp)
    end subroutine
  end subroutine
end module

