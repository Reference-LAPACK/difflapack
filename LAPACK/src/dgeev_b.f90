SUBROUTINE DGEEV_B(jobvl, jobvr, n, a, ad, lda, wr, wrd, wi, wid, vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)
  IMPLICIT NONE
  ! Analytical O(n^3) reverse mode via Giles (2008):
  !   ad = Re(VL_c * G_bar * VR_c^H)
  ! Uses complex representation internally to handle conjugate pairs.
  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), work(*), workd(*)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *), wr(*), wi(*), vl(ldvl, *), vr(ldvr, *)
  DOUBLE PRECISION, INTENT(IN) :: wrd(*), wid(*), vld(ldvl, *), vrd(ldvr, *)

  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)

  INTEGER :: i, j, k
  LOGICAL :: LSAME, use_vl, use_vr
  COMPLEX*16 :: uv

  DOUBLE PRECISION, ALLOCATABLE :: ac(:,:), vl_int(:,:), vr_int(:,:)
  COMPLEX*16, ALLOCATABLE :: wc(:), wdc(:), vl_c(:,:), vr_c(:,:)
  COMPLEX*16, ALLOCATABLE :: vld_c(:,:), vrd_c(:,:)
  COMPLEX*16, ALLOCATABLE :: G_bar(:,:), temp(:,:), ad_c(:,:)
  COMPLEX*16, ALLOCATABLE :: R_mat(:,:), L_mat(:,:), s_vec(:)

  EXTERNAL :: DGEEV, LSAME, ZGEMM

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')

  ALLOCATE(ac(n, n), vl_int(n, n), vr_int(n, n))
  ALLOCATE(wc(n), wdc(n), vl_c(n, n), vr_c(n, n))
  ALLOCATE(vld_c(n, n), vrd_c(n, n))
  ALLOCATE(G_bar(n, n), temp(n, n), ad_c(n, n))
  ALLOCATE(R_mat(n, n), L_mat(n, n), s_vec(n))

  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
    END DO
  END DO

  CALL DGEEV('V', 'V', n, ac, n, wr, wi, vl_int, n, vr_int, n, work, lwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ac, vl_int, vr_int, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
               G_bar, temp, ad_c, R_mat, L_mat, s_vec)
    RETURN
  END IF

  IF (use_vl) THEN
    DO j = 1, n
      DO i = 1, n
        vl(i, j) = vl_int(i, j)
      END DO
    END DO
  END IF
  IF (use_vr) THEN
    DO j = 1, n
      DO i = 1, n
        vr(i, j) = vr_int(i, j)
      END DO
    END DO
  END IF

  ! Build complex eigenvalues and eigenvectors from LAPACK real storage
  k = 1
  DO WHILE (k <= n)
    IF (k < n .AND. ABS(wi(k)) > EIG_TOL) THEN
      wc(k) = DCMPLX(wr(k), wi(k))
      wc(k+1) = DCMPLX(wr(k+1), wi(k+1))
      wdc(k) = DCMPLX(wrd(k), wid(k))
      wdc(k+1) = DCMPLX(wrd(k+1), wid(k+1))
      DO i = 1, n
        vr_c(i, k) = DCMPLX(vr_int(i, k), vr_int(i, k+1))
        vr_c(i, k+1) = DCMPLX(vr_int(i, k), -vr_int(i, k+1))
        vl_c(i, k) = DCMPLX(vl_int(i, k), vl_int(i, k+1))
        vl_c(i, k+1) = DCMPLX(vl_int(i, k), -vl_int(i, k+1))
      END DO
      IF (use_vr) THEN
        DO i = 1, n
          vrd_c(i, k) = DCMPLX(vrd(i, k), vrd(i, k+1))
          vrd_c(i, k+1) = DCMPLX(vrd(i, k), -vrd(i, k+1))
        END DO
      END IF
      IF (use_vl) THEN
        DO i = 1, n
          vld_c(i, k) = DCMPLX(vld(i, k), vld(i, k+1))
          vld_c(i, k+1) = DCMPLX(vld(i, k), -vld(i, k+1))
        END DO
      END IF
      k = k + 2
    ELSE
      wc(k) = DCMPLX(wr(k), 0.0D0)
      wdc(k) = DCMPLX(wrd(k), wid(k))
      DO i = 1, n
        vr_c(i, k) = DCMPLX(vr_int(i, k), 0.0D0)
        vl_c(i, k) = DCMPLX(vl_int(i, k), 0.0D0)
      END DO
      IF (use_vr) THEN
        DO i = 1, n
          vrd_c(i, k) = DCMPLX(vrd(i, k), 0.0D0)
        END DO
      END IF
      IF (use_vl) THEN
        DO i = 1, n
          vld_c(i, k) = DCMPLX(vld(i, k), 0.0D0)
        END DO
      END IF
      k = k + 1
    END IF
  END DO

  ! Compute biorthogonal norms
  DO k = 1, n
    uv = CZERO
    DO i = 1, n
      uv = uv + CONJG(vl_c(i, k)) * vr_c(i, k)
    END DO
    s_vec(k) = uv
    IF (ABS(uv) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(ac, vl_int, vr_int, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
                 G_bar, temp, ad_c, R_mat, L_mat, s_vec)
      RETURN
    END IF
  END DO

  ! Check for repeated eigenvalues
  DO i = 1, n
    DO j = i+1, n
      IF (ABS(wc(i) - wc(j)) < EIG_TOL) THEN
        IF (.NOT. (ABS(wi(i) + wi(j)) < EIG_TOL .AND. ABS(wr(i) - wr(j)) < EIG_TOL)) THEN
          info = -101
          DEALLOCATE(ac, vl_int, vr_int, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
                     G_bar, temp, ad_c, R_mat, L_mat, s_vec)
          RETURN
        END IF
      END IF
    END DO
  END DO

  ! Compute R = VR_c^H * vrd_c and L = VL_c^H * vld_c
  IF (use_vr) THEN
    CALL ZGEMM('C', 'N', n, n, n, CONE, vr_c, n, vrd_c, n, CZERO, R_mat, n)
  ELSE
    DO j = 1, n
      DO i = 1, n
        R_mat(i, j) = CZERO
      END DO
    END DO
  END IF

  IF (use_vl) THEN
    CALL ZGEMM('C', 'N', n, n, n, CONE, vl_c, n, vld_c, n, CZERO, L_mat, n)
  ELSE
    DO j = 1, n
      DO i = 1, n
        L_mat(i, j) = CZERO
      END DO
    END DO
  END IF

  ! Build G_bar matrix
  DO i = 1, n
    G_bar(i, i) = wdc(i) / CONJG(s_vec(i))
    DO j = 1, n
      IF (j /= i) THEN
        G_bar(j, i) = (R_mat(j, i) / CONJG(s_vec(j)) &
                     - CONJG(L_mat(i, j)) / CONJG(s_vec(i))) &
                     / CONJG(wc(i) - wc(j))
      END IF
    END DO
  END DO

  ! Compute ad_c = VL_c * G_bar * VR_c^H
  CALL ZGEMM('N', 'N', n, n, n, CONE, vl_c, n, G_bar, n, CZERO, temp, n)
  CALL ZGEMM('N', 'C', n, n, n, CONE, temp, n, vr_c, n, CZERO, ad_c, n)

  ! Extract real part
  DO j = 1, n
    DO i = 1, n
      ad(i, j) = DBLE(ad_c(i, j))
    END DO
  END DO

  DEALLOCATE(ac, vl_int, vr_int, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
             G_bar, temp, ad_c, R_mat, L_mat, s_vec)
END SUBROUTINE DGEEV_B
