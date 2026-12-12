module projected_normal_derivative
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use definitions, only: dp
  use sparse_matrices, only: csr_matrix,csr_spmv
  implicit none
  private
  public :: project_normal_derivative, complete_complement_curvature
contains
  subroutine project_normal_derivative(phi,derivative,projected)
    ! Algebraic Phi^dagger Hprime Phi; a physical standard-metric projection
    ! requires caller-supplied orthonormal Phi and Hermitian derivative.
    ! CSR structural validity is the caller responsibility.
    complex(dp),intent(in)::phi(:,:)
    type(csr_matrix),intent(in)::derivative
    complex(dp),allocatable,intent(out)::projected(:,:)
    complex(dp),allocatable::work(:)
    integer::j
    if(size(phi,1)/=derivative%nrows.or.derivative%nrows/=derivative%ncols) &
      error stop 'normal derivative projection shape mismatch'
    if(.not.all(ieee_is_finite(real(phi,dp))).or..not.all(ieee_is_finite(aimag(phi)))) &
      error stop 'nonfinite projection basis'
    if(.not.allocated(derivative%values)) error stop 'uninitialized derivative values'
    if(.not.all(ieee_is_finite(real(derivative%values,dp))).or. &
       .not.all(ieee_is_finite(aimag(derivative%values)))) error stop 'nonfinite derivative values'
    allocate(projected(size(phi,2),size(phi,2)),work(size(phi,1)))
    do j=1,size(phi,2)
      work=0._dp
      call csr_spmv(derivative,phi(:,j),work,cmplx(1._dp,0._dp,dp),cmplx(0._dp,0._dp,dp))
      projected(:,j)=matmul(conjg(transpose(phi)),work)
    enddo
    if(.not.all(ieee_is_finite(real(projected,dp))).or..not.all(ieee_is_finite(aimag(projected)))) &
      error stop 'nonfinite projected derivative'
  end subroutine
  subroutine complete_complement_curvature(edges,complement,coupling,bare,curvature)
    ! Coupling(q,i)=<q|Hprime|i>, in one orthonormal Gamma eigenbasis.
    ! Completeness is CONDITIONAL on the caller supplying ALL excluded states;
    ! dimensions cannot verify spectral completeness or basis consistency.
    ! Empty complement is valid only when the retained space is the full space.
    ! Curvature/bare units eV*A^2; fixed absolute Hermiticity gate 1e-10.
    ! This local expansion does not certify a global effective model.
    ! Symmetric-denominator local expansion; no denominator is discarded.
    real(dp),intent(in)::edges(:),complement(:)
    complex(dp),intent(in)::coupling(:,:),bare(:,:)
    complex(dp),allocatable,intent(out)::curvature(:,:)
    real(dp)::di,dj,ri,rj
    integer::i,j,q,m
    m=size(edges)
    if(m==0.or.any(shape(bare)/=[m,m]).or. &
       any(shape(coupling)/=[size(complement),m])) error stop 'curvature projection shape mismatch'
    if(.not.all(ieee_is_finite(edges)).or..not.all(ieee_is_finite(complement))) &
       error stop 'nonfinite projection energies'
    if(.not.all(ieee_is_finite(real(coupling,dp))).or..not.all(ieee_is_finite(aimag(coupling)))) &
       error stop 'nonfinite projection coupling'
    if(.not.all(ieee_is_finite(real(bare,dp))).or..not.all(ieee_is_finite(aimag(bare)))) &
       error stop 'nonfinite bare curvature'
    if(maxval(abs(bare-transpose(conjg(bare))))>1e-10_dp) error stop 'non-Hermitian bare curvature'
    curvature=bare
    do j=1,m
      do i=1,m
        do q=1,size(complement)
          di=edges(i)-complement(q);dj=edges(j)-complement(q)
          if(.not.ieee_is_finite(di).or..not.ieee_is_finite(dj)) &
            error stop 'nonfinite complement denominator'
          if(di==0._dp.or.dj==0._dp) error stop 'singular complement denominator'
          ri=1._dp/di;rj=1._dp/dj
          if(.not.ieee_is_finite(ri).or..not.ieee_is_finite(rj)) &
            error stop 'nonfinite reciprocal denominator'
          curvature(i,j)=curvature(i,j)+.5_dp*conjg(coupling(q,i))*coupling(q,j)*(ri+rj)
        enddo
      enddo
    enddo
    if(.not.all(ieee_is_finite(real(curvature,dp))).or..not.all(ieee_is_finite(aimag(curvature)))) &
       error stop 'nonfinite projected curvature'
  end subroutine
end module
