module levelset_ib_mod
  use kinds_mod
  implicit none
  public

contains

  ! Computes exact signed distance using Baerentzen & Aanaes angle-weighted pseudonormals
  subroutine compute_signed_distance_and_ib(mesh, grid, padding_ratio, ib_band_cells)
    type(tri_mesh_t), intent(in) :: mesh
    type(cartesian_grid_t), intent(inout) :: grid
    real(dp), intent(in) :: padding_ratio
    real(dp), intent(in) :: ib_band_cells
    real(dp) :: bmin(3), bmax(3), span(3), p(3), closest(3), best_closest(3)
    real(dp) :: d2, min_d2, dist, sgn, pseudo_n(3), band_width
    integer :: i, j, k, f_idx, best_f, feature_type, best_feature
    real(dp), allocatable :: edge_normals(:,:,:)

    bmin = minval(mesh%v, dim=2)
    bmax = maxval(mesh%v, dim=2)
    span = bmax - bmin
    grid%origin = bmin - padding_ratio * span
    grid%dx = (span * (1.0_dp + 2.0_dp * padding_ratio)) / real([grid%nx-1, grid%ny-1, grid%nz-1], dp)

    allocate(grid%phi(grid%nx, grid%ny, grid%nz))
    allocate(grid%ib_tag(grid%nx, grid%ny, grid%nz))

    ! Precompute edge pseudonormals (sum of adjacent face normals)
    allocate(edge_normals(3, 3, mesh%nf))
    call compute_edge_pseudonormals(mesh, edge_normals)

    band_width = ib_band_cells * maxval(grid%dx)

    !$omp parallel do collapse(3) private(i,j,k,p,min_d2,best_f,best_feature,best_closest,f_idx,closest,feature_type,d2,pseudo_n,sgn,dist)
    do k = 1, grid%nz
      do j = 1, grid%ny
        do i = 1, grid%nx
          p = grid%origin + real([i-1, j-1, k-1], dp) * grid%dx
          min_d2 = huge(1.0_dp)
          best_f = 1
          best_feature = 0
          best_closest = 0.0_dp

          do f_idx = 1, mesh%nf
            call point_triangle_closest(p, &
              mesh%v(:, mesh%f(1,f_idx)), &
              mesh%v(:, mesh%f(2,f_idx)), &
              mesh%v(:, mesh%f(3,f_idx)), &
              closest, feature_type)

            d2 = sum((p - closest)**2)
            if (d2 < min_d2) then
              min_d2 = d2
              best_f = f_idx
              best_feature = feature_type
              best_closest = closest
            end if
          end do

          ! Retrieve pseudonormal based on nearest simplex feature
          select case (best_feature)
          case (0) ! Interior of face
            pseudo_n = mesh%fn(:, best_f)
          case (1) ! Edge 1-2
            pseudo_n = edge_normals(:, 1, best_f)
          case (2) ! Edge 2-3
            pseudo_n = edge_normals(:, 2, best_f)
          case (3) ! Edge 3-1
            pseudo_n = edge_normals(:, 3, best_f)
          case (4) ! Vertex 1
            pseudo_n = mesh%vn(:, mesh%f(1, best_f))
          case (5) ! Vertex 2
            pseudo_n = mesh%vn(:, mesh%f(2, best_f))
          case (6) ! Vertex 3
            pseudo_n = mesh%vn(:, mesh%f(3, best_f))
          end select

          dist = sqrt(min_d2)
          if (dot_product(p - best_closest, pseudo_n) >= 0.0_dp) then
            sgn = 1.0_dp
          else
            sgn = -1.0_dp
          end if

          grid%phi(i,j,k) = sgn * dist

          ! Immersed Boundary classification:
          ! -1 = interior solid, 0 = exterior fluid, 1 = IB cut/forcing band
          if (abs(grid%phi(i,j,k)) <= band_width) then
            grid%ib_tag(i,j,k) = 1
          else if (grid%phi(i,j,k) < 0.0_dp) then
            grid%ib_tag(i,j,k) = -1
          else
            grid%ib_tag(i,j,k) = 0
          end if
        end do
      end do
    end do
    !$omp end parallel do

    deallocate(edge_normals)
  end subroutine compute_signed_distance_and_ib

  subroutine compute_edge_pseudonormals(mesh, edge_normals)
    type(tri_mesh_t), intent(in) :: mesh
    real(dp), intent(out) :: edge_normals(3, 3, mesh%nf)
    integer :: f1, f2, e1, e2, v1a, v1b, v2a, v2b
    real(dp) :: n_sum(3), l

    do f1 = 1, mesh%nf
      do e1 = 1, 3
        v1a = mesh%f(e1, f1)
        v1b = mesh%f(mod(e1, 3) + 1, f1)
        n_sum = mesh%fn(:, f1)

        ! Find adjacent face sharing edge (v1a, v1b)
        outer: do f2 = 1, mesh%nf
          if (f2 == f1) cycle
          do e2 = 1, 3
            v2a = mesh%f(e2, f2)
            v2b = mesh%f(mod(e2, 3) + 1, f2)
            if ((v1a == v2b .and. v1b == v2a) .or. (v1a == v2a .and. v1b == v2b)) then
              n_sum = n_sum + mesh%fn(:, f2)
              exit outer
            end if
          end do
        end do outer

        l = norm2_vec(n_sum)
        if (l > EPS) then
          edge_normals(:, e1, f1) = n_sum / l
        else
          edge_normals(:, e1, f1) = mesh%fn(:, f1)
        end if
      end do
    end do
  end subroutine compute_edge_pseudonormals

  ! Ericson (Real-Time Collision Detection) exact closest point on 3D triangle
  ! feature: 0=face, 1=edge12, 2=edge23, 3=edge31, 4=v1, 5=v2, 6=v3
  pure subroutine point_triangle_closest(p, a, b, c, closest, feature)
    real(dp), intent(in) :: p(3), a(3), b(3), c(3)
    real(dp), intent(out) :: closest(3)
    integer, intent(out) :: feature
    real(dp) :: ab(3), ac(3), ap(3), bp(3), cp(3)
    real(dp) :: d1, d2, d3, d4, d5, d6, vc, vb, va, denom, v, w

    ab = b - a; ac = c - a; ap = p - a
    d1 = dot_product(ab, ap)
    d2 = dot_product(ac, ap)
    if (d1 <= 0.0_dp .and. d2 <= 0.0_dp) then
      closest = a; feature = 4; return
    end if

    bp = p - b
    d3 = dot_product(ab, bp)
    d4 = dot_product(ac, bp)
    if (d3 >= 0.0_dp .and. d4 <= d3) then
      closest = b; feature = 5; return
    end if

    vc = d1*d4 - d3*d2
    if (vc <= 0.0_dp .and. d1 >= 0.0_dp .and. d3 <= 0.0_dp) then
      v = d1 / (d1 - d3)
      closest = a + v * ab; feature = 1; return
    end if

    cp = p - c
    d5 = dot_product(ab, cp)
    d6 = dot_product(ac, cp)
    if (d6 >= 0.0_dp .and. d5 <= d6) then
      closest = c; feature = 6; return
    end if

    vb = d5*d2 - d1*d6
    if (vb <= 0.0_dp .and. d2 >= 0.0_dp .and. d6 <= 0.0_dp) then
      w = d2 / (d2 - d6)
      closest = a + w * ac; feature = 3; return
    end if

    va = d3*d6 - d5*d4
    if (va <= 0.0_dp .and. (d4 - d3) >= 0.0_dp .and. (d5 - d6) >= 0.0_dp) then
      w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
      closest = b + w * (c - b); feature = 2; return
    end if

    denom = 1.0_dp / (va + vb + vc)
    v = vb * denom
    w = vc * denom
    closest = a + ab * v + ac * w
    feature = 0
  end subroutine point_triangle_closest

end module levelset_ib_mod
