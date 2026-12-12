! Forensic opt-in adapter. No existing production routine/API is replaced.
module strain_q1_adapter
  use definitions, only: dp,paramStruct,spatial_grid
  use strain_types, only: strain_result,strain_result_free
  use strain_q1_kernel, only: solve_q1
  use sparse_matrices, only: csr_matrix
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: compute_strain_wire_q1
contains
  subroutine compute_strain_wire_q1(grid,params,material_id,a0_ref,boundary,strain_out,periodic_x)
    type(spatial_grid),intent(in) :: grid
    type(paramStruct),intent(in) :: params(:)
    integer,intent(in) :: material_id(:)
    real(dp),intent(in) :: a0_ref
    character(len=*),intent(in) :: boundary
    type(strain_result),intent(inout) :: strain_out
    logical,intent(in),optional :: periodic_x
    real(dp),allocatable :: fields(:,:),u(:),eps(:,:),rhs(:)
    type(csr_matrix) :: raw
    real(dp) :: tol
    integer :: n,ngrid,i,j,ij,mid,flag,solve_error,release_error
    if(present(periodic_x)) then
      if(periodic_x) error stop 'Q1 adapter: periodic strip uses the existing separate route'
    end if
    if(grid%ndim/=2.or.grid%nx/=grid%ny) error stop 'Q1 adapter: square 2D grid required'
    n=grid%nx
    if(n<1.or.n>128) error stop 'Q1 adapter: bounded grid required'
    ngrid=grid%npoints()
    if(ngrid/=n*n) error stop 'Q1 adapter: inconsistent point count'
    if(.not.ieee_is_finite(grid%dx).or..not.ieee_is_finite(grid%dy)) error stop 'Q1 adapter: nonfinite spacing'
    if(grid%dx<=0.or.grid%dy<=0) error stop 'Q1 adapter: positive spacing required'
    tol=100*epsilon(1._dp)*max(1._dp,abs(grid%dx),abs(grid%dy))
    if(abs(grid%dx-grid%dy)>tol) error stop 'Q1 adapter: equal spacing required'
    if(.not.allocated(grid%x).or..not.allocated(grid%z).or..not.allocated(grid%coords)) &
      error stop 'Q1 adapter: coordinates required'
    if(size(grid%x)/=n.or.size(grid%z)/=n) error stop 'Q1 adapter: coordinate axis shape'
    if(size(grid%coords,1)/=2.or.size(grid%coords,2)/=ngrid) error stop 'Q1 adapter: coordinate shape'
    if(.not.all(ieee_is_finite(grid%x)).or..not.all(ieee_is_finite(grid%z)).or. &
      .not.all(ieee_is_finite(grid%coords))) error stop 'Q1 adapter: nonfinite coordinates'
    tol=100*epsilon(1._dp)*max(1._dp,maxval(abs(grid%x)),maxval(abs(grid%z)))
    if(n>1) then
      if(any(abs(grid%x(2:)-grid%x(:n-1)-grid%dx)>tol).or. &
        any(abs(grid%z(2:)-grid%z(:n-1)-grid%dy)>tol)) error stop 'Q1 adapter: nonuniform coordinates'
    end if
    do j=1,n
      do i=1,n
        ij=i+n*(j-1)
        if(abs(grid%coords(1,ij)-grid%x(i))>tol.or.abs(grid%coords(2,ij)-grid%z(j))>tol) &
          error stop 'Q1 adapter: coordinate ordering mismatch'
      end do
    end do
    if((allocated(grid%cell_volume).neqv.allocated(grid%face_fraction_x)).or. &
       (allocated(grid%cell_volume).neqv.allocated(grid%face_fraction_y))) &
      error stop 'Q1 adapter: incomplete cut-cell metadata'
    if(allocated(grid%cell_volume)) then
      if(size(grid%cell_volume)/=ngrid) error stop 'Q1 adapter: cell volume shape'
      if(size(grid%face_fraction_x,1)/=ngrid.or.size(grid%face_fraction_x,2)/=2.or. &
         size(grid%face_fraction_y,1)/=ngrid.or.size(grid%face_fraction_y,2)/=2) &
        error stop 'Q1 adapter: face fraction shape'
      if(.not.all(ieee_is_finite(grid%cell_volume)).or. &
         .not.all(ieee_is_finite(grid%face_fraction_x)).or. &
         .not.all(ieee_is_finite(grid%face_fraction_y))) error stop 'Q1 adapter: nonfinite cut-cell metadata'
      tol=100*epsilon(1._dp)
      if(any(abs(grid%cell_volume-1._dp)>tol).or.any(abs(grid%face_fraction_x-1._dp)>tol).or. &
        any(abs(grid%face_fraction_y-1._dp)>tol)) error stop 'Q1 adapter: full cells/faces required'
    end if
    if(size(material_id)/=ngrid.or.size(params)<1) error stop 'Q1 adapter: material shape'
    if(any(material_id<1).or.any(material_id>size(params))) error stop 'Q1 adapter: material index'
    if(allocated(grid%material_id)) then
      if(size(grid%material_id)/=ngrid) error stop 'Q1 adapter: grid material shape'
      if(any(grid%material_id/=material_id)) error stop 'Q1 adapter: material IDs disagree'
    end if
    if(.not.ieee_is_finite(a0_ref).or.a0_ref<=0) error stop 'Q1 adapter: invalid reference lattice'
    select case(trim(boundary))
    case('substrate');flag=1
    case('free');flag=2
    case default;error stop 'Q1 adapter: explicit substrate/free boundary required'
    end select
    allocate(fields(ngrid,4))
    do i=1,ngrid
      mid=material_id(i)
      if(.not.ieee_is_finite(params(mid)%a0).or.params(mid)%a0<=0) error stop 'Q1 adapter: material lattice'
      fields(i,:)=[params(mid)%C11,params(mid)%C12,params(mid)%C44,(a0_ref-params(mid)%a0)/params(mid)%a0]
    end do
    call solve_q1(n,grid%dx,fields,flag,u,eps,raw,rhs,solve_error,release_error)
    if(solve_error/=0.or.release_error/=0) error stop 'Q1 adapter: PARDISO failure'
    call strain_result_free(strain_out)
    allocate(strain_out%eps_xx(ngrid),strain_out%eps_yy(ngrid),strain_out%eps_zz(ngrid), &
      strain_out%eps_xy(ngrid),strain_out%eps_xz(ngrid),strain_out%eps_yz(ngrid))
    strain_out%eps_xx=eps(1,:);strain_out%eps_yy=eps(2,:);strain_out%eps_zz=fields(:,4)
    strain_out%eps_xy=eps(3,:);strain_out%eps_xz=0;strain_out%eps_yz=0
  end subroutine
end module
