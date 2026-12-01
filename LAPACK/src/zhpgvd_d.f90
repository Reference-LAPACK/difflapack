!  ZHPGVD_D: Forward-mode differentiated ZHPGVD (generalized Hermitian packed eigenvalue, DC)
!
!  Derivative formula (for distinct eigenvalues):
!    dλ_i = Re(v_i^H * (dA - λ_i*dB) * v_i) / (v_i^H * B * v_i)
!    dv_i = Σ_{j≠i} [F(i,j) * (v_j^H * (dA - λ_i*dB) * v_i) / (v_j^H * B * v_j)] * v_j
!
!  =====================================================================
SUBROUTINE ZHPGVD_D(itype, jobz, uplo, n, ap, apd, bp, bpd, w, wd, z, zd, ldz, &
                   work, workd, lwork, rwork, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldz, lwork, lrwork, liwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: ap(*), bp(*)
  COMPLEX*16, INTENT(IN) :: apd(*), bpd(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*)
  INTEGER :: iwork(*)

  COMPLEX*16, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  COMPLEX*16, ALLOCATABLE :: z_local(:,:), zd_local(:,:)
  COMPLEX*16, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  COMPLEX*16, ALLOCATABLE :: Fmat(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:)
  COMPLEX*16, ALLOCATABLE :: B_orig(:,:)
  COMPLEX*16, ALLOCATABLE :: ap_local(:), bp_local(:)
  COMPLEX*16, ALLOCATABLE :: z_temp(:,:)
  INTEGER :: npacked, ldz_temp

  COMPLEX*16, PARAMETER :: CZERO = (0.0d0, 0.0d0)
  COMPLEX*16, PARAMETER :: CONE = (1.0d0, 0.0d0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0d0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0d-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0d-10

  INTEGER :: i, j, k
  COMPLEX*16 :: v_dA_v, v_dB_v, numer
  DOUBLE PRECISION :: lambda_i, denom, diff_mag
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: ZHPGVD, ZGEMM, ZLACPY

  compute_z = LSAME(jobz, 'V')

  npacked = N * (N + 1) / 2

  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))
  ALLOCATE(ap_local(npacked), bp_local(npacked))
  DO i = 1, npacked
    ap_local(i) = AP(i)
    bp_local(i) = BP(i)
  END DO
  ldz_temp = N
  ALLOCATE(z_temp(ldz_temp, N))
  z_temp = CZERO
  IF (compute_z) THEN
    ALLOCATE(z_local(N, N), zd_local(N, N))
  END IF

  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        a_full(i, j) = ap_local(k)
        ad_full(i, j) = APD(k)
        a_full(j, i) = DCONJG(a_full(i, j))
        ad_full(j, i) = DCONJG(ad_full(i, j))
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        a_full(i, j) = ap_local(k)
        ad_full(i, j) = APD(k)
        a_full(j, i) = DCONJG(a_full(i, j))
        ad_full(j, i) = DCONJG(ad_full(i, j))
        k = k + 1
      END DO
    END DO
  END IF

  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        b_full(i, j) = bp_local(k)
        bd_full(i, j) = BPD(k)
        b_full(j, i) = DCONJG(b_full(i, j))
        bd_full(j, i) = DCONJG(bd_full(i, j))
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        b_full(i, j) = bp_local(k)
        bd_full(i, j) = BPD(k)
        b_full(j, i) = DCONJG(b_full(i, j))
        bd_full(j, i) = DCONJG(bd_full(i, j))
        k = k + 1
      END DO
    END DO
  END IF

  ALLOCATE(B_orig(N, N))
  CALL ZLACPY('A', N, N, b_full, N, B_orig, N)

  CALL ZHPGVD(itype, jobz, uplo, N, ap_local, bp_local, W, z_temp, ldz_temp, &
              work, lwork, rwork, lrwork, iwork, liwork, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(ap_local, bp_local, z_temp)
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    IF (compute_z) DEALLOCATE(z_local, zd_local)
    RETURN
  END IF

  DEALLOCATE(ap_local, bp_local)

  IF (compute_z) THEN
    CALL ZLACPY('A', N, N, z_temp, ldz_temp, Z, LDZ)
    DO j = 1, N
      DO i = 1, N
        ZD(i, j) = CZERO
      END DO
    END DO
    CALL ZLACPY('A', N, N, z_temp, ldz_temp, z_local, N)
    zd_local = CZERO
  END IF
  DEALLOCATE(z_temp)

  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
        IF (compute_z) DEALLOCATE(z_local, zd_local)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(N, N), dB_v(N, N), B_v(N, N))
  ALLOCATE(vBv_vec(N))
  IF (compute_z) THEN
    ALLOCATE(Fmat(N, N))
  END IF

  DO i = 1, N
    WD(i) = DZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO

  IF (compute_z) THEN
    CALL ZGEMM('N', 'N', N, N, N, CONE, ad_full, N, z_local, N, CZERO, dA_v, N)
    CALL ZGEMM('N', 'N', N, N, N, CONE, bd_full, N, z_local, N, CZERO, dB_v, N)
    CALL ZGEMM('N', 'N', N, N, N, CONE, B_orig, N, z_local, N, CZERO, B_v, N)
  END IF

  IF (compute_z) THEN
    DO i = 1, N
      vBv_vec(i) = DZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + DBLE(DCONJG(z_local(k, i)) * B_v(k, i))
      END DO
      IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
        INFO = -300
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, a_full, ad_full, b_full, bd_full)
        IF (compute_z) DEALLOCATE(z_local, zd_local, Fmat)
        RETURN
      END IF
    END DO

    DO i = 1, N
      lambda_i = W(i)

      v_dA_v = CZERO
      DO k = 1, N
        v_dA_v = v_dA_v + DCONJG(z_local(k, i)) * dA_v(k, i)
      END DO

      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + DCONJG(z_local(k, i)) * dB_v(k, i)
      END DO

      numer = v_dA_v - DCMPLX(lambda_i, 0.0d0) * v_dB_v
      denom = vBv_vec(i)
      WD(i) = DBLE(numer) / denom
    END DO
  ELSE
    DO i = 1, N
      WD(i) = DZERO
    END DO
  END IF

  IF (compute_z) THEN
    Fmat = CZERO
    DO i = 1, N
      DO j = 1, N
        IF (i /= j) THEN
          Fmat(i, j) = CONE / DCMPLX(W(i) - W(j), 0.0d0)
        END IF
      END DO
    END DO

    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          numer = CZERO
          DO k = 1, N
            numer = numer + DCONJG(z_local(k, j)) * (dA_v(k, i) - DCMPLX(lambda_i, 0.0d0) * dB_v(k, i))
          END DO
          denom = vBv_vec(j)

          DO k = 1, N
            zd_local(k, i) = zd_local(k, i) + Fmat(i, j) * (numer / DCMPLX(denom, 0.0d0)) * z_local(k, j)
          END DO
        END IF
      END DO
    END DO

    DO i = 1, N
      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + DCONJG(z_local(k, i)) * dB_v(k, i)
      END DO
      numer = -v_dB_v / DCMPLX(2.0d0, 0.0d0)
      DO k = 1, N
        zd_local(k, i) = zd_local(k, i) + numer * z_local(k, i)
      END DO
    END DO

    CALL ZLACPY('A', N, N, zd_local, N, ZD, LDZ)
  END IF

  DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
  IF (compute_z) THEN
    DEALLOCATE(z_local, zd_local, dA_v, dB_v, B_v, vBv_vec, Fmat)
  ELSE
    DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  END IF

END SUBROUTINE ZHPGVD_D
