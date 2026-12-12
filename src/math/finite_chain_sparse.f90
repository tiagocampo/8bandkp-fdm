module finite_chain_sparse
  use definitions, only: dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_next_after
  use sparse_matrices, only: csr_matrix
  use linalg, only: zgetrf, zgetrs
  use eigensolver, only: eigensolver_result, EIGEN_MODE_FULL, EIGEN_MODE_ENERGY, &
    EIGEN_PROVENANCE_FULL, EIGEN_PROVENANCE_ENERGY, EIGEN_STATUS_CONVERGED, &
    EIGEN_RESIDUAL_TOL, EIGEN_NUMERICAL_TOL
  use outward_intervals, only: real_interval_t, interval_ok
  use hermitian_gap_bounds, only: enclose_block_contact_ldos, gap_success
  implicit none
  private
  public :: build_block_chain_csr, lorentzian_omitted_tail_bound, block_chain_ldos, block_chain_contact_solve
  public :: block_chain_ldos_sum, block_chain_ldos_regions, block_chain_contact_ldos_sample
  public :: select_central_pair
contains
  ! Select the returned-count central pair from a complete certified FULL
  ! spectrum or a complete symmetric ENERGY window. PHS energy closure uses
  ! EIGEN_NUMERICAL_TOL times max(1, |E|); that same tolerance permits only
  ! roundoff-sized sign excursions at the central pair. The returned indices
  ! are local to the returned array (M), never the matrix dimension (N).
  subroutine select_central_pair(result,negative_index,positive_index,e_zero,isolation,err_stat)
    type(eigensolver_result), intent(in) :: result
    integer, intent(out) :: negative_index, positive_index, err_stat
    real(dp), intent(out) :: e_zero, isolation
    integer :: n, m, i
    real(dp) :: scale, next_positive

    negative_index=0; positive_index=0; e_zero=0.0_dp; isolation=0.0_dp
    err_stat=1
    n=result%matrix_dimension
    m=result%nev_found
    if(n<4.or.m<4.or.m>n.or.mod(m,2)/=0) return
    if(.not.result%converged.or..not.result%selection_complete.or. &
       .not.result%numerically_certified.or.result%status_quality/=EIGEN_STATUS_CONVERGED.or. &
       result%backend_info/=0) return
    if(.not.ieee_is_finite(result%max_scaled_residual).or. &
       .not.ieee_is_finite(result%max_normalization_error).or. &
       .not.ieee_is_finite(result%max_orthogonality_error)) return
    if(result%max_scaled_residual<0.0_dp.or.result%max_scaled_residual>EIGEN_RESIDUAL_TOL.or. &
       result%max_normalization_error<0.0_dp.or.result%max_normalization_error>EIGEN_NUMERICAL_TOL.or. &
       result%max_orthogonality_error<0.0_dp.or.result%max_orthogonality_error>EIGEN_NUMERICAL_TOL) return
    if(trim(result%backend_name)/='dense LAPACK'.and.trim(result%backend_name)/='FEAST') return
    if(result%returned_count/=m.or..not.allocated(result%eigenvalues).or. &
       .not.allocated(result%eigenvectors).or..not.allocated(result%global_indices)) return
    if(size(result%eigenvalues)/=m.or.size(result%eigenvectors,1)/=n.or. &
       size(result%eigenvectors,2)/=m.or.size(result%global_indices)/=m) return
    if(any(.not.ieee_is_finite(result%eigenvalues)).or. &
       any(.not.ieee_is_finite(real(result%eigenvectors,dp))).or. &
       any(.not.ieee_is_finite(aimag(result%eigenvectors)))) return

    select case(result%requested_mode)
    case(EIGEN_MODE_FULL)
      if(result%provenance/=EIGEN_PROVENANCE_FULL.or.m/=n) return
      if(result%requested_il/=1.or.result%requested_iu/=n.or.result%requested_count/=n.or. &
         result%returned_il/=1.or.result%returned_iu/=n) return
      do i=1,m
        if(result%global_indices(i)/=i) return
      end do
    case(EIGEN_MODE_ENERGY)
      if(result%provenance/=EIGEN_PROVENANCE_ENERGY) return
      if(.not.ieee_is_finite(result%requested_emin).or. &
         .not.ieee_is_finite(result%requested_emax)) return
      if(result%requested_emin>=0.0_dp.or.result%requested_emax<=0.0_dp.or. &
         result%requested_emin>=result%requested_emax) return
      scale=max(1.0_dp,abs(result%requested_emin),abs(result%requested_emax))
      if(abs(result%requested_emin+result%requested_emax)>EIGEN_NUMERICAL_TOL*scale) return
      if(result%returned_il<1.or.result%returned_iu>n.or. &
         result%returned_iu-result%returned_il+1/=m) return
      do i=1,m
        if(result%global_indices(i)/=result%returned_il+i-1) return
        if(result%eigenvalues(i)<result%requested_emin.or. &
           result%eigenvalues(i)>result%requested_emax) return
      end do
    case default
      return
    end select

    do i=2,m
      if(result%eigenvalues(i)<result%eigenvalues(i-1)) return
    end do
    do i=1,m
      scale=max(1.0_dp,abs(result%eigenvalues(i)),abs(result%eigenvalues(m+1-i)))
      if(abs(result%eigenvalues(i)+result%eigenvalues(m+1-i))>EIGEN_NUMERICAL_TOL*scale) return
    end do
    negative_index=m/2
    positive_index=negative_index+1
    scale=max(1.0_dp,abs(result%eigenvalues(negative_index)),abs(result%eigenvalues(positive_index)))
    if(result%eigenvalues(negative_index)>EIGEN_NUMERICAL_TOL*scale.or. &
       result%eigenvalues(positive_index)<-EIGEN_NUMERICAL_TOL*scale) then
      negative_index=0; positive_index=0
      return
    end if
    e_zero=max(abs(result%eigenvalues(negative_index)),abs(result%eigenvalues(positive_index)))
    next_positive=abs(result%eigenvalues(positive_index+1))
    isolation=next_positive/max(e_zero,1.0e-14_dp)
    if(.not.ieee_is_finite(isolation)) then
      negative_index=0; positive_index=0; e_zero=0.0_dp; isolation=0.0_dp
      return
    end if
    err_stat=0
  end subroutine select_central_pair

  ! Keep the original full-LDOS entry point ABI for existing callers.
  subroutine block_chain_ldos(onsite,hopping,n_sites,energies,eta,ldos,err_stat)
    complex(dp), intent(in) :: onsite(:,:), hopping(:,:)
    integer, intent(in) :: n_sites
    real(dp), intent(in) :: energies(:), eta
    real(dp), allocatable, intent(out) :: ldos(:,:,:)
    integer, intent(out) :: err_stat
    call block_chain_ldos_impl(onsite,hopping,n_sites,energies,eta,ldos=ldos,err_stat=err_stat)
  end subroutine block_chain_ldos

  subroutine block_chain_ldos_sum(onsite,hopping,n_sites,energies,eta,site_sum,err_stat)
    complex(dp), intent(in) :: onsite(:,:), hopping(:,:)
    integer, intent(in) :: n_sites
    real(dp), intent(in) :: energies(:), eta
    real(dp), allocatable, intent(out) :: site_sum(:,:)
    integer, intent(out) :: err_stat
    call block_chain_ldos_impl(onsite,hopping,n_sites,energies,eta,err_stat=err_stat,site_sum=site_sum)
  end subroutine block_chain_ldos_sum

  subroutine block_chain_ldos_regions(onsite,hopping,n_sites,energies,eta,regions,averages,err_stat)
    complex(dp), intent(in) :: onsite(:,:), hopping(:,:)
    integer, intent(in) :: n_sites, regions(:,:)
    real(dp), intent(in) :: energies(:), eta
    real(dp), allocatable, intent(out) :: averages(:,:)
    integer, intent(out) :: err_stat
    call block_chain_ldos_impl(onsite,hopping,n_sites,energies,eta,err_stat=err_stat, &
      regions=regions,region_ldos=averages)
  end subroutine block_chain_ldos_regions

  subroutine block_chain_ldos_impl(onsite,hopping,n_sites,energies,eta,ldos,err_stat,site_sum,regions,region_ldos)
    complex(dp), intent(in) :: onsite(:,:), hopping(:,:)
    integer, intent(in) :: n_sites
    real(dp), intent(in) :: energies(:), eta
    real(dp), allocatable, optional, intent(out) :: ldos(:,:,:), site_sum(:,:)
    real(dp), allocatable, optional, intent(out) :: region_ldos(:,:)
    integer, optional, intent(in) :: regions(:,:)
    real(dp), allocatable :: site_values(:), region_sites(:)
    integer, intent(out) :: err_stat
    integer :: b, e, i, j, info, region
    integer, allocatable :: piv(:)
    complex(dp), allocatable :: left(:,:,:), right(:,:), right_next(:,:), m(:,:), lu(:,:), inv(:,:), rhs(:,:), product(:,:)
    complex(dp), allocatable :: identity(:,:), hopping_adjoint(:,:)
    complex(dp) :: z
    real(dp) :: scale, residual, tol, rho, site_total

    err_stat=1
    if (.not. present(ldos) .and. .not. present(site_sum) .and. .not. present(region_ldos)) return
    if (present(region_ldos) .neqv. present(regions)) return
    if (present(regions)) then
      if(size(regions,1)/=2 .or. size(regions,2)<1) return
      if(any(regions(1,:)<1) .or. any(regions(2,:)>n_sites)) return
      if(any(regions(1,:)>regions(2,:))) return
    end if
    b=size(onsite,1)
    if(b<1.or.size(onsite,2)/=b.or.n_sites<1) return
    if(size(hopping,1)/=b.or.size(hopping,2)/=b.or.size(energies)<1) return
    if(.not.ieee_is_finite(eta).or.eta<=0.0_dp) return
    if(any(.not.ieee_is_finite(energies))) return
    if(any(.not.ieee_is_finite(real(onsite,dp))).or.any(.not.ieee_is_finite(aimag(onsite))).or. &
       any(.not.ieee_is_finite(real(hopping,dp))).or.any(.not.ieee_is_finite(aimag(hopping)))) return
    scale=max(1.0_dp,maxval(abs(real(onsite,dp))),maxval(abs(aimag(onsite))))
    if(maxval(abs(onsite/scale-conjg(transpose(onsite/scale))))>100.0_dp*epsilon(scale)) return
    if(present(ldos)) then
      allocate(ldos(b,n_sites,size(energies)),stat=info)
      if(info/=0) return
    end if
    if(present(site_sum)) then
      allocate(site_sum(n_sites,size(energies)),stat=info)
      if(info/=0) goto 900
    end if
    if(present(region_ldos)) then
      allocate(region_ldos(size(regions,2),size(energies)),region_sites(n_sites),stat=info)
      if(info/=0) goto 900
    end if
    allocate(left(b,b,n_sites),right(b,b),right_next(b,b), &
      m(b,b),lu(b,b),inv(b,b),rhs(b,b),product(b,b),identity(b,b),hopping_adjoint(b,b), &
      piv(b),site_values(b),stat=info)
    if(info/=0) goto 900
    identity=identity_value(b)
    hopping_adjoint=conjg(transpose(hopping))
    tol=1000.0_dp*epsilon(1.0_dp)*real(max(1,b),dp)
    do e=1,size(energies)
      z=cmplx(energies(e),eta,dp)
      do i=1,n_sites
        m=z*identity-onsite
        if(i>1) m=m-matmul(hopping_adjoint,matmul(left(:,:,i-1),hopping))
        call checked_inverse(m,left(:,:,i),info,tol)
        if(info/=0) goto 900
      end do
      ! The right-connected Green function is needed only for the next site.
      ! Keep one block while traversing backwards instead of an entire chain.
      do i=n_sites,1,-1
        m=z*identity-onsite
        if(i<n_sites) m=m-matmul(hopping,matmul(right_next,hopping_adjoint))
        call checked_inverse(m,right,info,tol)
        if(info/=0) goto 900

        m=z*identity-onsite
        if(i>1) m=m-matmul(hopping_adjoint,matmul(left(:,:,i-1),hopping))
        if(i<n_sites) m=m-matmul(hopping,matmul(right_next,hopping_adjoint))
        call checked_inverse(m,inv,info,tol)
        if(info/=0) goto 900
        do j=1,b
          rho=-aimag(inv(j,j))/acos(-1.0_dp)
          if(.not.ieee_is_finite(rho).or.rho < -tol*max(1.0_dp,abs(real(inv(j,j),dp)), &
              abs(aimag(inv(j,j))))) goto 900
          site_values(j)=max(0.0_dp,rho)
        end do
        if(present(ldos)) ldos(:,i,e)=site_values
        if(present(site_sum) .or. present(region_ldos)) then
          site_total=sum(site_values)
          if(.not.ieee_is_finite(site_total)) goto 900
          if(present(site_sum)) site_sum(i,e)=site_total
          if(present(region_ldos)) region_sites(i)=site_total
        end if
        right_next=right
      end do
      if(present(region_ldos)) then
        do region=1,size(regions,2)
          region_ldos(region,e)=sum(region_sites(regions(1,region):regions(2,region))) / &
            real(regions(2,region)-regions(1,region)+1,dp)
          if(.not.ieee_is_finite(region_ldos(region,e))) goto 900
        end do
      end if
    end do
    err_stat=0
    return
900 continue
    if(present(ldos)) then
      if(allocated(ldos)) deallocate(ldos)
    end if
    if(present(site_sum)) then
      if(allocated(site_sum)) deallocate(site_sum)
    end if
    if(present(region_ldos)) then
      if(allocated(region_ldos)) deallocate(region_ldos)
    end if
  contains
    function identity_value(n) result(id)
      integer,intent(in)::n
      complex(dp)::id(n,n)
      integer::q
      id=cmplx(0.0_dp,0.0_dp,dp)
      do q=1,n
        id(q,q)=cmplx(1.0_dp,0.0_dp,dp)
      end do
    end function
    subroutine checked_inverse(a,out,status,threshold)
      complex(dp),intent(in)::a(:,:)
      complex(dp),intent(out)::out(:,:)
      integer,intent(out)::status
      real(dp),intent(in)::threshold
      call checked_inverse_matrix(a,out,lu,rhs,product,piv,status,threshold)
    end subroutine
  end subroutine block_chain_ldos_impl

  ! Approximate full-chain selected resolvent columns. The block LU factors
  ! are shared by all selector columns at this energy; this is not a global
  ! residual certificate.
  subroutine block_chain_contact_solve(onsite,hopping,n_sites,energy,eta,selector_rows,x,err_stat)
    complex(dp), intent(in) :: onsite(:,:), hopping(:,:)
    integer, intent(in) :: n_sites, selector_rows(:)
    real(dp), intent(in) :: energy, eta
    complex(dp), allocatable, intent(out) :: x(:,:,:)
    integer, intent(out) :: err_stat
    integer :: b, n, r, i, j, q, orbital, info
    integer, allocatable :: piv(:)
    complex(dp), allocatable :: schur_inv(:,:,:), forward(:,:,:), diag(:,:), work(:,:), lu(:,:), rhs(:,:), product(:,:)
    complex(dp) :: z
    real(dp) :: tol

    err_stat=1
    b=size(onsite,1); r=size(selector_rows)
    if(b<1.or.size(onsite,2)/=b.or.n_sites<1.or.r<1) return
    if(size(hopping,1)/=b.or.size(hopping,2)/=b) return
    if(.not.ieee_is_finite(energy).or..not.ieee_is_finite(eta).or.eta<=0.0_dp) return
    if(any(.not.ieee_is_finite(real(onsite,dp))).or.any(.not.ieee_is_finite(aimag(onsite))).or. &
       any(.not.ieee_is_finite(real(hopping,dp))).or.any(.not.ieee_is_finite(aimag(hopping)))) return
    if(any(onsite/=conjg(transpose(onsite)))) return
    if(n_sites>huge(n)/b) return
    n=n_sites*b
    do i=1,r
      if(selector_rows(i)<1.or.selector_rows(i)>n) return
      if(i>1) then
        if(any(selector_rows(1:i-1)==selector_rows(i))) return
      end if
    end do
    allocate(x(b,n_sites,r),schur_inv(b,b,n_sites),forward(b,r,n_sites),diag(b,b), &
      work(b,r),lu(b,b),rhs(b,b),product(b,b),piv(b),stat=info)
    if(info/=0) then
      if(allocated(x)) deallocate(x)
      return
    end if
    x=cmplx(0.0_dp,0.0_dp,dp); forward=cmplx(0.0_dp,0.0_dp,dp)
    z=cmplx(energy,eta,dp)
    if(.not.ieee_is_finite(real(z,dp)).or..not.ieee_is_finite(aimag(z))) goto 900
    tol=1000.0_dp*epsilon(1.0_dp)*real(max(1,b),dp)
    do i=1,n_sites
      diag=-onsite
      do q=1,b
        diag(q,q)=diag(q,q)+z
      end do
      if(i>1) diag=diag-matmul(conjg(transpose(hopping)),matmul(schur_inv(:,:,i-1),hopping))
      call checked_inverse_matrix(diag,schur_inv(:,:,i),lu,rhs,product,piv,info,tol)
      if(info/=0) goto 900
      work=cmplx(0.0_dp,0.0_dp,dp)
      do j=1,r
        if((selector_rows(j)-1)/b+1==i) then
          orbital=mod(selector_rows(j)-1,b)+1
          work(orbital,j)=cmplx(1.0_dp,0.0_dp,dp)
        end if
      end do
      if(i>1) work=work+matmul(conjg(transpose(hopping)),forward(:,:,i-1))
      forward(:,:,i)=matmul(schur_inv(:,:,i),work)
      if(any(.not.ieee_is_finite(real(forward(:,:,i),dp))).or.any(.not.ieee_is_finite(aimag(forward(:,:,i))))) goto 900
    end do
    x(:,n_sites,:)=forward(:,:,n_sites)
    do i=n_sites-1,1,-1
      x(:,i,:)=forward(:,:,i)+matmul(schur_inv(:,:,i),matmul(hopping,x(:,i+1,:)))
      if(any(.not.ieee_is_finite(real(x(:,i,:),dp))).or.any(.not.ieee_is_finite(aimag(x(:,i,:))))) goto 900
    end do
    err_stat=0
    return
900 continue
    if(allocated(x)) deallocate(x)
  end subroutine block_chain_contact_solve

  ! Approximate a generic selected-row LDOS, then enclose its contact solve.
  subroutine block_chain_contact_ldos_sample(onsite,hopping,n_sites,energy,eta,selector_rows, &
      n_region,ldos,err_stat)
    complex(dp), intent(in) :: onsite(:,:),hopping(:,:)
    integer, intent(in) :: n_sites,selector_rows(:),n_region
    real(dp), intent(in) :: energy,eta
    type(real_interval_t), intent(out) :: ldos
    integer, intent(out) :: err_stat
    complex(dp), allocatable :: x(:,:,:)
    integer :: status

    ldos=real_interval_t(); err_stat=1
    if(n_region<1.or.n_region>n_sites)return
    call block_chain_contact_solve(onsite,hopping,n_sites,energy,eta,selector_rows,x,err_stat)
    if(err_stat/=0)return
    call enclose_block_contact_ldos(onsite,hopping,energy,eta,selector_rows,x,n_region,ldos,status)
    if(status/=gap_success.or..not.interval_ok(ldos))then
      ldos=real_interval_t(); err_stat=1; return
    end if
    err_stat=0
  end subroutine block_chain_contact_ldos_sample

  subroutine checked_inverse_matrix(a,out,lu,rhs,product,piv,status,threshold)
    complex(dp), intent(in) :: a(:,:)
    complex(dp), intent(out) :: out(:,:), lu(:,:), rhs(:,:), product(:,:)
    integer, intent(out) :: piv(:), status
    real(dp), intent(in) :: threshold
    real(dp) :: amax,xmax,factor,den,residual
    integer :: n,q
    n=size(a,1); status=1
    if(size(a,2)/=n.or.size(out,1)/=n.or.size(out,2)/=n) return
    if(any(.not.ieee_is_finite(real(a,dp))).or.any(.not.ieee_is_finite(aimag(a)))) return
    lu=a; rhs=cmplx(0.0_dp,0.0_dp,dp)
    do q=1,n
      rhs(q,q)=cmplx(1.0_dp,0.0_dp,dp)
    end do
    call zgetrf(n,n,lu,n,piv,status)
    if(status/=0) return
    if(any(.not.ieee_is_finite(real(lu,dp))).or.any(.not.ieee_is_finite(aimag(lu)))) then
      status=1; return
    end if
    call zgetrs('N',n,n,lu,n,piv,rhs,n,status)
    if(status/=0) return
    if(any(.not.ieee_is_finite(real(rhs,dp))).or.any(.not.ieee_is_finite(aimag(rhs)))) then
      status=1; return
    end if
    product=matmul(a,rhs)
    if(any(.not.ieee_is_finite(real(product,dp))).or.any(.not.ieee_is_finite(aimag(product)))) then
      status=1; return
    end if
    amax=max(maxval(abs(real(a,dp))),maxval(abs(aimag(a))))
    xmax=max(maxval(abs(real(rhs,dp))),maxval(abs(aimag(rhs))))
    factor=2.0_dp*real(n,dp)
    if(amax>0.0_dp) then
      if(xmax>huge(den)/factor/amax) then
        status=1; return
      end if
    end if
    den=max(1.0_dp,amax*xmax*factor)
    product=product-identity_value(n)
    residual=max(maxval(abs(real(product,dp))),maxval(abs(aimag(product))))/den
    if(.not.ieee_is_finite(residual).or.residual>threshold) then
      status=1; return
    end if
    out=rhs; status=0
  contains
    function identity_value(n) result(id)
      integer, intent(in) :: n
      complex(dp) :: id(n,n)
      integer :: k
      id=cmplx(0.0_dp,0.0_dp,dp)
      do k=1,n
        id(k,k)=cmplx(1.0_dp,0.0_dp,dp)
      end do
    end function identity_value
  end subroutine checked_inverse_matrix

  subroutine build_block_chain_csr(onsite, hopping, n_sites, matrix, err_stat)
    complex(dp), intent(in) :: onsite(:,:), hopping(:,:)
    integer, intent(in) :: n_sites
    type(csr_matrix), intent(out) :: matrix
    integer, intent(out) :: err_stat
    integer :: b, n, nnz, row, site, orbital, other, k, col
    real(dp) :: scale, tol

    err_stat = 1
    b = size(onsite,1)
    if (b < 1 .or. size(onsite,2) /= b) return
    if (size(hopping,1) /= b .or. size(hopping,2) /= b .or. n_sites < 1) return
    if (any(.not. ieee_is_finite(real(onsite,dp))) .or. &
        any(.not. ieee_is_finite(aimag(onsite))) .or. &
        any(.not. ieee_is_finite(real(hopping,dp))) .or. &
        any(.not. ieee_is_finite(aimag(hopping)))) return
    scale = max(1.0_dp, maxval(abs(real(onsite,dp))), maxval(abs(aimag(onsite))))
    tol = 100.0_dp * epsilon(scale)
    if (maxval(abs(onsite/scale-conjg(transpose(onsite/scale)))) > tol) return
    if (n_sites > huge(n)/b) return
    n = n_sites*b
    if (b > huge(nnz)/b) return
    if (n_sites > (huge(nnz)/(b*b))/3) return
    nnz = b*b*(3*n_sites-2)

    matrix%nrows=n; matrix%ncols=n; matrix%nnz=nnz
    allocate(matrix%rowptr(n+1), matrix%colind(nnz), matrix%values(nnz))
    k=1
    do site=1,n_sites
      do orbital=1,b
        row=(site-1)*b+orbital
        matrix%rowptr(row)=k
        if (site>1) then
          do other=1,b
            col=(site-2)*b+other
            matrix%colind(k)=col
            matrix%values(k)=conjg(hopping(other,orbital))
            k=k+1
          end do
        end if
        do other=1,b
          col=(site-1)*b+other
          matrix%colind(k)=col
          matrix%values(k)=onsite(orbital,other)
          k=k+1
        end do
        if (site<n_sites) then
          do other=1,b
            col=site*b+other
            matrix%colind(k)=col
            matrix%values(k)=hopping(orbital,other)
            k=k+1
          end do
        end if
      end do
    end do
    matrix%rowptr(n+1)=k
    err_stat=0
  end subroutine build_block_chain_csr

  subroutine lorentzian_omitted_tail_bound(eta, distance, missing_weight, bound, err_stat)
    real(dp), intent(in) :: eta, distance, missing_weight
    real(dp), intent(out) :: bound
    integer, intent(out) :: err_stat
    real(dp) :: scale, scaled_eta, scaled_distance, weight_over_scale, log_bound, log_min
    integer :: i

    bound=0.0_dp
    err_stat=1
    if (.not. ieee_is_finite(eta) .or. .not. ieee_is_finite(distance) .or. &
        .not. ieee_is_finite(missing_weight)) return
    if (eta<=0.0_dp .or. distance<=0.0_dp .or. missing_weight<0.0_dp) return
    if (missing_weight==0.0_dp) then
      err_stat=0
      return
    end if
    scale=max(eta,distance)
    scaled_eta=eta/scale
    scaled_distance=distance/scale
    weight_over_scale=missing_weight/scale
    if (ieee_is_finite(weight_over_scale) .and. weight_over_scale>0.0_dp .and. scaled_eta>0.0_dp) then
      bound=(weight_over_scale*scaled_eta) / &
        (acos(-1.0_dp)*(scaled_distance**2+scaled_eta**2))
      if (ieee_is_finite(bound) .and. bound>=tiny(bound)) then
        do i=1,4
          bound=ieee_next_after(bound,huge(bound))
        end do
        if (ieee_is_finite(bound)) err_stat=0
        return
      end if
    end if

    ! The scaled fast path can still underflow or overflow an intermediate;
    ! evaluate those extremes in log space so representable results survive.
    log_bound=log(missing_weight)+log(eta)-log(acos(-1.0_dp)) - &
      2.0_dp*log(scale)-log(scaled_distance**2+scaled_eta**2)
    log_bound=log_bound+8.0_dp*epsilon(log_bound)*(abs(log(missing_weight))+ &
      abs(log(eta))+abs(log(acos(-1.0_dp)))+2.0_dp*abs(log(scale))+ &
      abs(log(scaled_distance**2+scaled_eta**2)))
    if (.not. ieee_is_finite(log_bound) .or. log_bound>log(huge(bound))) return
    log_min=log(nearest(0.0_dp,1.0_dp))
    if (log_bound<log_min) then
      bound=nearest(0.0_dp,1.0_dp)
    else
      bound=exp(log_bound)
      if (.not. ieee_is_finite(bound) .or. bound<=0.0_dp) then
        bound=0.0_dp
        return
      end if
      ! The log margin plus upward ULP steps cover finite-precision log/exp.
      do i=1,8
        bound=ieee_next_after(bound,huge(bound))
      end do
      if (.not. ieee_is_finite(bound)) then
        bound=0.0_dp
        return
      end if
    end if
    err_stat=0
  end subroutine lorentzian_omitted_tail_bound
end module finite_chain_sparse
