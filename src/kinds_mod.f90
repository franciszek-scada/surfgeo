module kinds_mod
  use, intrinsic :: iso_fortran_env, only: dp => real64, i32 => int32
  implicit none
  public

  real(dp), parameter :: PI = 3.14159265358979323846_dp
  real(dp), parameter :: TWO_PI = 2.0_dp * PI
  real(dp), parameter :: EPS = 1.0e-12_dp

  type :: tri_mesh_t
    integer :: nv = 0
    integer :: nf = 0
    real(dp), allocatable :: v(:,:)       ! (3, nv) vertex coordinates
    integer,  allocatable :: f(:,:)       ! (3, nf) 1-based vertex indices
    real(dp), allocatable :: fn(:,:)      ! (3, nf) unit face normals
    real(dp), allocatable :: fa(:)        ! (nf) face areas
    real(dp), allocatable :: vn(:,:)      ! (3, nv) angle-weighted vertex normals
    real(dp), allocatable :: va(:)        ! (nv) mixed Voronoi vertex dual areas
    real(dp), allocatable :: H(:)         ! (nv) discrete mean curvature
    real(dp), allocatable :: K(:)         ! (nv) discrete Gaussian curvature
  end type tri_mesh_t

  type :: cartesian_grid_t
    integer :: nx = 0, ny = 0, nz = 0
    real(dp) :: origin(3) = 0.0_dp
    real(dp) :: dx(3) = 1.0_dp
    real(dp), allocatable :: phi(:,:,:)   ! Signed distance level-set function
    integer,  allocatable :: ib_tag(:,:,:)! 0 = fluid (phi > 0), 1 = IB cut cell, -1 = solid (phi < 0)
  end type cartesian_grid_t

contains

  pure function cross_product(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)
  end function cross_product

  pure function norm2_vec(a) result(n)
    real(dp), intent(in) :: a(3)
    real(dp) :: n
    n = sqrt(a(1)*a(1) + a(2)*a(2) + a(3)*a(3))
  end function norm2_vec

  subroutine generate_icosphere(mesh, radius, subdivisions)
    type(tri_mesh_t), intent(out) :: mesh
    real(dp), intent(in) :: radius
    integer, intent(in) :: subdivisions
    real(dp) :: t, len_v
    integer :: i, s, nf_old, nv_old, v1, v2, v3, a, b, c
    real(dp), allocatable :: v_tmp(:,:)
    integer, allocatable :: f_tmp(:,:)

    t = (1.0_dp + sqrt(5.0_dp)) / 2.0_dp
    mesh%nv = 12
    mesh%nf = 20
    allocate(mesh%v(3, 12), mesh%f(3, 20))

    mesh%v(:,1)  = [-1.0_dp,  t, 0.0_dp]; mesh%v(:,2)  = [ 1.0_dp,  t, 0.0_dp]
    mesh%v(:,3)  = [-1.0_dp, -t, 0.0_dp]; mesh%v(:,4)  = [ 1.0_dp, -t, 0.0_dp]
    mesh%v(:,5)  = [ 0.0_dp, -1.0_dp,  t]; mesh%v(:,6)  = [ 0.0_dp,  1.0_dp,  t]
    mesh%v(:,7)  = [ 0.0_dp, -1.0_dp, -t]; mesh%v(:,8)  = [ 0.0_dp,  1.0_dp, -t]
    mesh%v(:,9)  = [ t, 0.0_dp, -1.0_dp]; mesh%v(:,10) = [ t, 0.0_dp,  1.0_dp]
    mesh%v(:,11) = [-t, 0.0_dp, -1.0_dp]; mesh%v(:,12) = [-t, 0.0_dp,  1.0_dp]

    mesh%f(:,1)  = [1, 12, 6];  mesh%f(:,2)  = [1, 6, 2];   mesh%f(:,3)  = [1, 2, 8]
    mesh%f(:,4)  = [1, 8, 11];  mesh%f(:,5)  = [1, 11, 12]; mesh%f(:,6)  = [2, 6, 10]
    mesh%f(:,7)  = [6, 12, 5];  mesh%f(:,8)  = [12, 11, 3]; mesh%f(:,9)  = [11, 8, 7]
    mesh%f(:,10) = [8, 2, 9];   mesh%f(:,11) = [4, 10, 5];  mesh%f(:,12) = [4, 5, 3]
    mesh%f(:,13) = [4, 3, 7];   mesh%f(:,14) = [4, 7, 9];   mesh%f(:,15) = [4, 9, 10]
    mesh%f(:,16) = [5, 10, 6];  mesh%f(:,17) = [3, 5, 12];  mesh%f(:,18) = [7, 3, 11]
    mesh%f(:,19) = [9, 7, 8];   mesh%f(:,20) = [10, 9, 2]

    do s = 1, subdivisions
      nf_old = mesh%nf
      nv_old = mesh%nv
      allocate(v_tmp(3, nv_old + 3*nf_old))
      allocate(f_tmp(3, 4*nf_old))
      v_tmp(:, 1:nv_old) = mesh%v(:, 1:nv_old)
      mesh%nv = nv_old

      do i = 1, nf_old
        v1 = mesh%f(1, i); v2 = mesh%f(2, i); v3 = mesh%f(3, i)
        a = get_or_add_midpoint(v_tmp, mesh%nv, v1, v2)
        b = get_or_add_midpoint(v_tmp, mesh%nv, v2, v3)
        c = get_or_add_midpoint(v_tmp, mesh%nv, v3, v1)

        f_tmp(:, 4*i - 3) = [v1, a, c]
        f_tmp(:, 4*i - 2) = [v2, b, a]
        f_tmp(:, 4*i - 1) = [v3, c, b]
        f_tmp(:, 4*i)     = [a, b, c]
      end do

      deallocate(mesh%v, mesh%f)
      allocate(mesh%v(3, mesh%nv), mesh%f(3, 4*nf_old))
      mesh%v = v_tmp(:, 1:mesh%nv)
      mesh%f = f_tmp
      mesh%nf = 4*nf_old
      deallocate(v_tmp, f_tmp)
    end do

    do i = 1, mesh%nv
      len_v = norm2_vec(mesh%v(:, i))
      mesh%v(:, i) = (radius / len_v) * mesh%v(:, i)
    end do
  end subroutine generate_icosphere

  integer function get_or_add_midpoint(verts, nv, idx1, idx2) result(idx)
    real(dp), intent(inout) :: verts(:,:)
    integer, intent(inout) :: nv
    integer, intent(in) :: idx1, idx2
    real(dp) :: mid(3)
    integer :: k

    mid = 0.5_dp * (verts(:, idx1) + verts(:, idx2))
    do k = 1, nv
      if (norm2_vec(verts(:, k) - mid) < 1.0e-9_dp) then
        idx = k
        return
      end if
    end do
    nv = nv + 1
    verts(:, nv) = mid
    idx = nv
  end function get_or_add_midpoint

end module kinds_mod
