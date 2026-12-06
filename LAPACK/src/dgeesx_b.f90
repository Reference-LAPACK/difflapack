SUBROUTINE DGEESX_B(jobvs, sort, select, sense, n, a, ad, lda, sdim, &
                    wr, wrd, wi, wid, vs, vsd, ldvs, rconde, rcondv, &
                    work, workd, lwork, iwork, liwork, bwork, info)
  IMPLICIT NONE
  ! Analytical O(n^3) reverse mode for real expert Schur decomposition.
  ! Eigenvalue part uses complex representation internally.
  ! VS part uses real Sylvester equation (DTRSYL).
  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: n, lda, ldvs, lwork, liwork
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(OUT) :: rconde, rcondv
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *), wr(*), wi(*), vs(ldvs, *)
  DOUBLE PRECISION, INTENT(IN) :: wrd(*), wid(*), vsd(ldvs, *)
  INTEGER :: iwork(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)

  INTEGER :: i, j, k, m_eig, info2
  LOGICAL :: LSAME, use_vs
  COMPLEX*16 :: uv, alpha_i
  DOUBLE PRECISION :: trsyl_scale

  DOUBLE PRECISION, ALLOCATABLE :: T(:,:), VS_local(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: VL_real(:,:), VR_real(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: G_bar(:,:), P_bar(:,:), temp_r(:,:)
  COMPLEX*16, ALLOCATABLE :: wdc(:), VL_c(:,:), VR_c(:,:)
  COMPLEX*16, ALLOCATABLE :: G_bar_c(:,:), s_vec(:)
  DOUBLE PRECISION, ALLOCATABLE :: eig_work(:)

  EXTERNAL :: DGEESX, LSAME, DGEMM, DTREVC, DTRSYL, ZGEMM

  info = 0
  use_vs = LSAME(jobvs, 'V')

  IF (n <= 0) THEN
    sdim = 0
    RETURN
  END IF

  ALLOCATE(T(n,n), VS_local(n,n))
  ALLOCATE(VL_real(n,n), VR_real(n,n))
  ALLOCATE(G_bar(n,n), P_bar(n,n), temp_r(n,n))
  ALLOCATE(wdc(n), VL_c(n,n), VR_c(n,n))
  ALLOCATE(G_bar_c(n,n), s_vec(n))
  ALLOCATE(eig_work(3*n))

  DO j = 1, n
    DO i = 1, n
      T(i,j) = a(i,j)
    END DO
  END DO

  CALL DGEESX('V', sort, select, sense, n, T, n, sdim, wr, wi, VS_local, n, &
                rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(T, VS_local, VL_real, VR_real, G_bar, P_bar, temp_r, &
               wdc, VL_c, VR_c, G_bar_c, s_vec, eig_work)
    RETURN
  END IF

  IF (use_vs) THEN
    DO j = 1, n
      DO i = 1, n
        vs(i,j) = VS_local(i,j)
      END DO
    END DO
  END IF

  DO i = 1, n
    DO j = i+1, n
      IF (ABS(DCMPLX(wr(i)-wr(j), wi(i)-wi(j))) < EIG_TOL) THEN
        IF (.NOT. (ABS(wi(i) + wi(j)) < EIG_TOL .AND. ABS(wr(i) - wr(j)) < EIG_TOL)) THEN
          info = -200
          DEALLOCATE(T, VS_local, VL_real, VR_real, G_bar, P_bar, temp_r, &
                     wdc, VL_c, VR_c, G_bar_c, s_vec, eig_work)
          RETURN
        END IF
      END IF
    END DO
  END DO

  CALL DTREVC('B', 'A', bwork, n, T, n, VL_real, n, VR_real, n, n, m_eig, eig_work, info2)

  k = 1
  DO WHILE (k <= n)
    IF (k < n .AND. ABS(wi(k)) > EIG_TOL) THEN
      wdc(k) = DCMPLX(wrd(k), wid(k))
      wdc(k+1) = DCMPLX(wrd(k+1), wid(k+1))
      DO i = 1, n
        VR_c(i,k) = DCMPLX(VR_real(i,k), VR_real(i,k+1))
        VR_c(i,k+1) = DCMPLX(VR_real(i,k), -VR_real(i,k+1))
        VL_c(i,k) = DCMPLX(VL_real(i,k), VL_real(i,k+1))
        VL_c(i,k+1) = DCMPLX(VL_real(i,k), -VL_real(i,k+1))
      END DO
      k = k + 2
    ELSE
      wdc(k) = DCMPLX(wrd(k), wid(k))
      DO i = 1, n
        VR_c(i,k) = DCMPLX(VR_real(i,k), 0.0D0)
        VL_c(i,k) = DCMPLX(VL_real(i,k), 0.0D0)
      END DO
      k = k + 1
    END IF
  END DO

  DO k = 1, n
    uv = CZERO
    DO i = 1, n
      uv = uv + DCONJG(VL_c(i,k)) * VR_c(i,k)
    END DO
    s_vec(k) = uv
    IF (ABS(uv) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(T, VS_local, VL_real, VR_real, G_bar, P_bar, temp_r, &
                 wdc, VL_c, VR_c, G_bar_c, s_vec, eig_work)
      RETURN
    END IF
  END DO

  DO i = 1, n
    alpha_i = wdc(i) / DCONJG(s_vec(i))
    DO k = 1, n
      VL_c(k,i) = alpha_i * VL_c(k,i)
    END DO
  END DO
  CALL ZGEMM('N', 'C', n, n, n, CONE, VL_c, n, VR_c, n, CZERO, G_bar_c, n)

  DO j = 1, n
    DO i = 1, n
      G_bar(i,j) = DBLE(G_bar_c(i,j))
    END DO
  END DO

  IF (use_vs) THEN
    CALL DGEMM('T', 'N', n, n, n, 1.0D0, VS_local, n, vsd, ldvs, 0.0D0, P_bar, n)

    DO j = 1, n
      DO i = 1, j
        temp_r(i,j) = 0.0D0
      END DO
      DO i = j+1, n
        temp_r(i,j) = P_bar(i,j) - P_bar(j,i)
      END DO
    END DO

    CALL DTRSYL('T', 'T', -1, n, n, T, n, T, n, temp_r, n, trsyl_scale, info2)

    DO j = 1, n
      DO i = j+1, n
        G_bar(i,j) = G_bar(i,j) - temp_r(i,j) / trsyl_scale
      END DO
    END DO
  END IF

  CALL DGEMM('N', 'N', n, n, n, 1.0D0, VS_local, n, G_bar, n, 0.0D0, temp_r, n)
  CALL DGEMM('N', 'T', n, n, n, 1.0D0, temp_r, n, VS_local, n, 0.0D0, ad, lda)

  DEALLOCATE(T, VS_local, VL_real, VR_real, G_bar, P_bar, temp_r, &
             wdc, VL_c, VR_c, G_bar_c, s_vec, eig_work)
END SUBROUTINE DGEESX_B
