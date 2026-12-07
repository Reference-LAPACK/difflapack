!  DGGEV_B: Reverse-mode differentiated DGGEV (generalized non-symmetric)
!
!  Computes adjoint matrices Ā and B̄ for the generalized eigenvalue problem.
!
!  Formula (Giles 2008, §6):
!    Ā = VL_c * G_bar * VR_c^H
!    B̄ = -VL_c * diag(λ) * G_bar * VR_c^H
!
!  where G_bar(i,i) = λ̄_i / conj(s_i), s_i = l_i^H B r_i
!  and G_bar(j,i) for j≠i follows from the resolvent identity.
!
!  On entry: ALPHARD, ALPHAID contain dλ (the eigenvalue adjoint seed).
!            BETAD is ignored (we store dλ, not individual α/β derivatives).
!            VLD, VRD contain eigenvector adjoint seeds (can be zero).
!
!  On exit: AD contains Ā, BD contains B̄.
!
!  =====================================================================
SUBROUTINE DGGEV_B(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                   alphar, alphard, alphai, alphaid, beta, betad, &
                   vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *), bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: alphar(*), alphai(*), beta(*)
  DOUBLE PRECISION, INTENT(IN) :: alphard(*), alphaid(*), betad(*)
  DOUBLE PRECISION, INTENT(OUT) :: vl(ldvl, *), vr(ldvr, *)
  DOUBLE PRECISION, INTENT(IN) :: vld(ldvl, *), vrd(ldvr, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)

  DOUBLE PRECISION, PARAMETER :: ZERO = 0.0D0, ONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)

  INTEGER :: i, j, k, lwmin, info_ev
  LOGICAL :: LSAME, use_vl, use_vr
  COMPLEX*16 :: uv

  DOUBLE PRECISION, ALLOCATABLE :: bsave(:,:), ac(:,:), bc(:,:)
  COMPLEX*16, ALLOCATABLE :: wc(:), wdc(:)
  COMPLEX*16, ALLOCATABLE :: vl_c(:,:), vr_c(:,:)
  COMPLEX*16, ALLOCATABLE :: vld_c(:,:), vrd_c(:,:)
  COMPLEX*16, ALLOCATABLE :: G_bar(:,:), temp(:,:), ad_c(:,:), bd_c(:,:)
  COMPLEX*16, ALLOCATABLE :: B_vr_c(:,:), B_vl_c(:,:)
  COMPLEX*16, ALLOCATABLE :: R_mat(:,:), L_mat(:,:), s_vec(:)

  EXTERNAL :: DGGEV, LSAME, ZGEMM, DGEMM

  info = 0
  use_vl = LSAME(jobvl, 'V')
  use_vr = LSAME(jobvr, 'V')

  IF (n <= 0) THEN
    IF (lwork == -1) work(1) = DBLE(1)
    RETURN
  END IF

  lwmin = 8 * n
  IF (lwork == -1) THEN
    work(1) = DBLE(lwmin)
    RETURN
  END IF

  ALLOCATE(bsave(n, n), ac(n, n), bc(n, n))
  DO j = 1, n
    DO i = 1, n
      ac(i, j) = a(i, j)
      bc(i, j) = b(i, j)
      bsave(i, j) = b(i, j)
    END DO
  END DO

  CALL DGGEV('V', 'V', n, ac, n, bc, n, alphar, alphai, beta, &
             vl, n, vr, n, work, lwork, info_ev)
  IF (info_ev /= 0) THEN
    info = info_ev
    DEALLOCATE(bsave, ac, bc)
    RETURN
  END IF

  ALLOCATE(wc(n), wdc(n))
  ALLOCATE(vl_c(n, n), vr_c(n, n))
  ALLOCATE(vld_c(n, n), vrd_c(n, n))
  ALLOCATE(G_bar(n, n), temp(n, n), ad_c(n, n), bd_c(n, n))
  ALLOCATE(B_vr_c(n, n), B_vl_c(n, n))
  ALLOCATE(R_mat(n, n), L_mat(n, n), s_vec(n))

  ! Build complex eigenvalues and eigenvectors from LAPACK real storage
  k = 1
  DO WHILE (k <= n)
    IF (k < n .AND. ABS(alphai(k)) > EIG_TOL * MAX(ABS(alphar(k)), ABS(beta(k)), ONE)) THEN
      IF (ABS(beta(k)) < DEF_TOL) THEN
        info = -100
        GOTO 999
      END IF
      wc(k) = DCMPLX(alphar(k)/beta(k), alphai(k)/beta(k))
      wc(k+1) = DCMPLX(alphar(k+1)/beta(k+1), alphai(k+1)/beta(k+1))
      wdc(k) = DCMPLX(alphard(k), alphaid(k))
      wdc(k+1) = DCMPLX(alphard(k+1), alphaid(k+1))
      DO i = 1, n
        vr_c(i, k) = DCMPLX(vr(i, k), vr(i, k+1))
        vr_c(i, k+1) = DCMPLX(vr(i, k), -vr(i, k+1))
        vl_c(i, k) = DCMPLX(vl(i, k), vl(i, k+1))
        vl_c(i, k+1) = DCMPLX(vl(i, k), -vl(i, k+1))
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
      IF (ABS(beta(k)) < DEF_TOL) THEN
        info = -100
        GOTO 999
      END IF
      wc(k) = DCMPLX(alphar(k)/beta(k), ZERO)
      wdc(k) = DCMPLX(alphard(k), alphaid(k))
      DO i = 1, n
        vr_c(i, k) = DCMPLX(vr(i, k), ZERO)
        vl_c(i, k) = DCMPLX(vl(i, k), ZERO)
      END DO
      IF (use_vr) THEN
        DO i = 1, n
          vrd_c(i, k) = DCMPLX(vrd(i, k), ZERO)
        END DO
      END IF
      IF (use_vl) THEN
        DO i = 1, n
          vld_c(i, k) = DCMPLX(vld(i, k), ZERO)
        END DO
      END IF
      k = k + 1
    END IF
  END DO

  ! Compute B*VR and B*VL in complex form
  ! B_vr_c(i,j) = sum_k bsave(i,k) * vr_c(k,j)
  DO j = 1, n
    DO i = 1, n
      B_vr_c(i, j) = CZERO
      DO k = 1, n
        B_vr_c(i, j) = B_vr_c(i, j) + DCMPLX(bsave(i, k), ZERO) * vr_c(k, j)
      END DO
    END DO
  END DO

  DO j = 1, n
    DO i = 1, n
      B_vl_c(i, j) = CZERO
      DO k = 1, n
        B_vl_c(i, j) = B_vl_c(i, j) + DCMPLX(bsave(i, k), ZERO) * vl_c(k, j)
      END DO
    END DO
  END DO

  ! Compute biorthogonal norms s_i = l_i^H B r_i
  DO k = 1, n
    uv = CZERO
    DO i = 1, n
      uv = uv + CONJG(vl_c(i, k)) * B_vr_c(i, k)
    END DO
    s_vec(k) = uv
    IF (ABS(uv) < DEF_TOL) THEN
      info = -100
      GOTO 999
    END IF
  END DO

  ! Compute R = VR_c^H * vrd_c and L = VL_c^H * vld_c
  IF (use_vr) THEN
    CALL ZGEMM('C', 'N', n, n, n, CONE, vr_c, n, vrd_c, n, CZERO, R_mat, n)
  ELSE
    R_mat = CZERO
  END IF

  IF (use_vl) THEN
    CALL ZGEMM('C', 'N', n, n, n, CONE, vl_c, n, vld_c, n, CZERO, L_mat, n)
  ELSE
    L_mat = CZERO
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

  ! Compute Ā = VL_c * G_bar * VR_c^H
  CALL ZGEMM('N', 'N', n, n, n, CONE, vl_c, n, G_bar, n, CZERO, temp, n)
  CALL ZGEMM('N', 'C', n, n, n, CONE, temp, n, vr_c, n, CZERO, ad_c, n)

  ! Compute B̄ = -VL_c * diag(conj(λ)) * G_bar * VR_c^H
  DO j = 1, n
    DO i = 1, n
      temp(i, j) = CONJG(wc(i)) * G_bar(i, j)
    END DO
  END DO
  CALL ZGEMM('N', 'N', n, n, n, CONE, vl_c, n, temp, n, CZERO, bd_c, n)
  CALL ZGEMM('N', 'C', n, n, n, CONE, bd_c, n, vr_c, n, CZERO, temp, n)

  ! Extract real parts
  DO j = 1, n
    DO i = 1, n
      ad(i, j) = DBLE(ad_c(i, j))
      bd(i, j) = -DBLE(temp(i, j))
    END DO
  END DO

999 CONTINUE
  DEALLOCATE(bsave, ac, bc, wc, wdc, vl_c, vr_c, vld_c, vrd_c, &
             G_bar, temp, ad_c, bd_c, B_vr_c, B_vl_c, R_mat, L_mat, s_vec)

END SUBROUTINE DGGEV_B
