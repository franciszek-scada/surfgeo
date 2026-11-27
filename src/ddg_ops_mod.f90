module ddg_ops_mod
  use kinds_mod
  implicit none
  public

contains

  subroutine compute_mesh_geometry(mesh, total_area, signed_vol, euler_char, bbox_min, bbox_max)
    type(tri_mesh_t), intent(inout) :: mesh
    real(dp), intent(out) :: total_area, signed_vol, bbox_min(3), bbox_max(3)
    integer, intent(out) :: euler_char
    integer :: i, k, i1, i2, i3, n_edges
    real(dp) :: p1(3), p2(3), p3(3), e1(3), e2(3), e3(3), cr(3), l1, l2, l3
    real(dp) :: ang(3), cot1, cot2, cot3, area_f, voronoi_contrib
    real(dp), allocatable :: laplacian(:,:), angle_sum(:)
    integer, allocatable :: edge_list(:,:)

    if (.not. allocated(mesh%fn)) allocate(mesh%fn(3, mesh%nf))
    if (.not. allocated(mesh%fa)) allocate(mesh%fa(mesh%nf))
    if (.not. allocated(mesh%vn)) allocate(mesh%vn(3, mesh%nv))
    if (.not. allocated(mesh%va)) allocate(mesh%va(mesh%nv))
    if (.not. allocated(mesh%H))  allocate(mesh%H(mesh%nv))
    if (.not. allocated(mesh%K))  allocate(mesh%K(mesh%nv))

    allocate(laplacian(3, mesh%nv), angle_sum(mesh%nv))
    mesh%vn = 0.0_dp
    mesh%va = 0.0_dp
    laplacian = 0.0_dp
    angle_sum = 0.0_dp
    total_area = 0.0_dp
    signed_vol = 0.0_dp

    bbox_min = minval(mesh%v, dim=2)
    bbox_max = maxval(mesh%v, dim=2)

    do i = 1, mesh%nf
      i1 = mesh%f(1, i); i2 = mesh%f(2, i); i3 = mesh%f(3, i)
      p1 = mesh%v(:, i1); p2 = mesh%v(:, i2); p3 = mesh%v(:, i3)

      e1 = p3 - p2   ! Opposite v1
      e2 = p1 - p3   ! Opposite v2
      e3 = p2 - p1   ! Opposite v3

      cr = cross_product(e3, -e2)
      area_f = 0.5_dp * norm2_vec(cr)
      mesh%fa(i) = area_f
      total_area = total_area + area_f

      if (area_f > EPS) then
        mesh%fn(:, i) = cr / (2.0_dp * area_f)
      else
        mesh%fn(:, i) = [0.0_dp, 0.0_dp, 1.0_dp]
      end if

      ! Signed tetrahedron volume via divergence theorem
      signed_vol = signed_vol + dot_product(p1, cross_product(p2, p3)) / 6.0_dp

      ! Interior angles at v1, v2, v3
      l1 = norm2_vec(e1); l2 = norm2_vec(e2); l3 = norm2_vec(e3)
      ang(1) = safe_acos(dot_product(p2 - p1, p3 - p1) / max(l3*l2, EPS))
      ang(2) = safe_acos(dot_product(p3 - p2, p1 - p2) / max(l1*l3, EPS))
      ang(3) = safe_acos(dot_product(p1 - p3, p2 - p3) / max(l2*l1, EPS))

      angle_sum(i1) = angle_sum(i1) + ang(1)
      angle_sum(i2) = angle_sum(i2) + ang(2)
      angle_sum(i3) = angle_sum(i3) + ang(3)

      ! Angle-weighted vertex normals
      mesh%vn(:, i1) = mesh%vn(:, i1) + ang(1) * mesh%fn(:, i)
      mesh%vn(:, i2) = mesh%vn(:, i2) + ang(2) * mesh%fn(:, i)
      mesh%vn(:, i3) = mesh%vn(:, i3) + ang(3) * mesh%fn(:, i)

      ! Cotangents of interior angles
      cot1 = cos(ang(1)) / max(sin(ang(1)), EPS)
      cot2 = cos(ang(2)) / max(sin(ang(2)), EPS)
      cot3 = cos(ang(3)) / max(sin(ang(3)), EPS)

      ! Mixed Voronoi / Barycentric dual area (Meyer et al. 2003)
      if (ang(1) <= 0.5_dp*PI .and. ang(2) <= 0.5_dp*PI .and. ang(3) <= 0.5_dp*PI) then
        mesh%va(i1) = mesh%va(i1) + 0.125_dp * (l3*l3*cot2 + l2*l2*cot3)
        mesh%va(i2) = mesh%va(i2) + 0.125_dp * (l1*l1*cot3 + l3*l3*cot1)
        mesh%va(i3) = mesh%va(i3) + 0.125_dp * (l2*l2*cot1 + l1*l1*cot2)
      else
        do k = 1, 3
          if (ang(k) > 0.5_dp*PI) then
            voronoi_contrib = 0.5_dp * area_f
          else
            voronoi_contrib = 0.25_dp * area_f
          end if
          mesh%va(mesh%f(k, i)) = mesh%va(mesh%f(k, i)) + voronoi_contrib
        end do
      end if

      ! Cotangent Laplace-Beltrami operator: sum_j (cot alpha_ij + cot beta_ij)(x_j - x_i)
      laplacian(:, i1) = laplacian(:, i1) + cot3*(p2 - p1) + cot2*(p3 - p1)
      laplacian(:, i2) = laplacian(:, i2) + cot1*(p3 - p2) + cot3*(p1 - p2)
      laplacian(:, i3) = laplacian(:, i3) + cot2*(p1 - p3) + cot1*(p2 - p3)
    end do

    do i = 1, mesh%nv
      l1 = norm2_vec(mesh%vn(:, i))
      if (l1 > EPS) mesh%vn(:, i) = mesh%vn(:, i) / l1

      if (mesh%va(i) > EPS) then
        ! Gaussian curvature via angle defect: K_i = (2*pi - sum theta_j) / A_i
        mesh%K(i) = (TWO_PI - angle_sum(i)) / mesh%va(i)
        ! Mean curvature normal: Delta_S x = -2 H n  =>  H = -0.25 * (laplacian . n) / A_i
        mesh%H(i) = -0.25_dp * dot_product(laplacian(:, i), mesh%vn(:, i)) / mesh%va(i)
      else
        mesh%K(i) = 0.0_dp
        mesh%H(i) = 0.0_dp
      end if
    end do

    ! Count unique edges for Euler characteristic V - E + F
    allocate(edge_list(2, 3*mesh%nf))
    n_edges = 0
    do i = 1, mesh%nf
      call insert_edge(edge_list, n_edges, mesh%f(1,i), mesh%f(2,i))
      call insert_edge(edge_list, n_edges, mesh%f(2,i), mesh%f(3,i))
      call insert_edge(edge_list, n_edges, mesh%f(3,i), mesh%f(1,i))
    end do
    euler_char = mesh%nv - n_edges + mesh%nf

    deallocate(laplacian, angle_sum, edge_list)
  end subroutine compute_mesh_geometry

  subroutine taubin_smooth(mesh, iterations, lambda, mu)
    type(tri_mesh_t), intent(inout) :: mesh
    integer, intent(in) :: iterations
    real(dp), intent(in) :: lambda, mu
    integer :: it, i, i1, i2, i3
    real(dp) :: p1(3), p2(3), p3(3), e1(3), e2(3), e3(3), l1, l2, l3
    real(dp) :: ang(3), cot1, cot2, cot3
    real(dp), allocatable :: disp(:,:), w_sum(:)

    allocate(disp(3, mesh%nv), w_sum(mesh%nv))

    do it = 1, iterations
      ! Step 1: Shrinking pass (+lambda)
      call laplacian_step(mesh, lambda, disp, w_sum)
      ! Step 2: Inflating pass (mu < 0)
      call laplacian_step(mesh, mu, disp, w_sum)
    end do

    deallocate(disp, w_sum)
  contains
    subroutine laplacian_step(m, factor, d, ws)
      type(tri_mesh_t), intent(inout) :: m
      real(dp), intent(in) :: factor
      real(dp), intent(inout) :: d(:,:), ws(:)

      d = 0.0_dp
      ws = 0.0_dp
      do i = 1, m%nf
        i1 = m%f(1, i); i2 = m%f(2, i); i3 = m%f(3, i)
        p1 = m%v(:, i1); p2 = m%v(:, i2); p3 = m%v(:, i3)
        e1 = p3 - p2; e2 = p1 - p3; e3 = p2 - p1
        l1 = norm2_vec(e1); l2 = norm2_vec(e2); l3 = norm2_vec(e3)

        ang(1) = safe_acos(dot_product(p2 - p1, p3 - p1) / max(l3*l2, EPS))
        ang(2) = safe_acos(dot_product(p3 - p2, p1 - p2) / max(l1*l3, EPS))
        ang(3) = safe_acos(dot_product(p1 - p3, p2 - p3) / max(l2*l1, EPS))

        cot1 = max(cos(ang(1)) / max(sin(ang(1)), EPS), 0.0_dp)
        cot2 = max(cos(ang(2)) / max(sin(ang(2)), EPS), 0.0_dp)
        cot3 = max(cos(ang(3)) / max(sin(ang(3)), EPS), 0.0_dp)

        d(:, i1) = d(:, i1) + cot3*(p2 - p1) + cot2*(p3 - p1)
        d(:, i2) = d(:, i2) + cot1*(p3 - p2) + cot3*(p1 - p2)
        d(:, i3) = d(:, i3) + cot2*(p1 - p3) + cot1*(p2 - p3)

        ws(i1) = ws(i1) + cot3 + cot2
        ws(i2) = ws(i2) + cot1 + cot3
        ws(i3) = ws(i3) + cot2 + cot1
      end do

      do i = 1, m%nv
        if (ws(i) > EPS) then
          m%v(:, i) = m%v(:, i) + factor * (d(:, i) / ws(i))
        end if
      end do
    end subroutine laplacian_step
  end subroutine taubin_smooth

  pure real(dp) function safe_acos(x)
    real(dp), intent(in) :: x
    safe_acos = acos(max(-1.0_dp, min(1.0_dp, x)))
  end function safe_acos

  subroutine insert_edge(edges, n_edges, a, b)
    integer, intent(inout) :: edges(:,:), n_edges
    integer, intent(in) :: a, b
    integer :: u, v, k
    u = min(a, b); v = max(a, b)
    do k = 1, n_edges
      if (edges(1, k) == u .and. edges(2, k) == v) return
    end do
    n_edges = n_edges + 1
    edges(1, n_edges) = u
    edges(2, n_edges) = v
  end subroutine insert_edge

end module ddg_ops_mod
