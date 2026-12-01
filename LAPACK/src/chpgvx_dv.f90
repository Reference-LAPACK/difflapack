!  CHPGVX_DV: vector forward mode — one primal CHPGVX, then CGEMM per direction (Hermitian packed).
!
!  =====================================================================
SUBROUTINE CHPGVX_DV(itype, jobz, range, uplo, n, ap, apd, bp, bpd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
    work, workd, lwork, rwork, rworkd, lrwork, iwork, ifail, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldz, lwork, n, il, iu, ndir, lrwork
  INTEGER, INTENT(OUT) :: m
  CHARACTER, INTENT(IN) :: range
  REAL, INTENT(IN) :: abstol, vl, vu
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ap(*), bp(*)
  COMPLEX, INTENT(IN) :: apd(ndir, n*(n+1)/2), bpd(ndir, n*(n+1)/2)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n), zd(ndir, ldz, n)
  COMPLEX :: work(*), workd(*)
  REAL :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)
  INTEGER, INTENT(OUT) :: ifail(*)

  INTEGER :: idir, i, j, k, npack, kk, irow
  COMPLEX :: v_dA_v, v_dB_v, numer
  REAL :: lambda_i, denom
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: CHPGVX, CGEMM, CLACPY

  COMPLEX, PARAMETER :: CZERO = (0.0e0, 0.0e0), CONE = (1.0e0, 0.0e0)
  REAL, PARAMETER :: DZERO = 0.0e0
  REAL, PARAMETER :: EIG_TOL = 1.0e-8, DEF_TOL = 1.0e-10

  COMPLEX, ALLOCATABLE :: ap_local(:), bp_local(:)
  COMPLEX, ALLOCATABLE :: B_orig(:, :), ad_full(:, :), bd_full(:, :)
  COMPLEX, ALLOCATABLE :: dA_v(:, :), dB_v(:, :), B_v(:, :)
  COMPLEX, ALLOCATABLE :: Fmat(:, :)
  REAL, ALLOCATABLE :: vBv_vec(:)

  compute_z = LSAME(jobz, 'V')
  wd = DZERO
  IF (compute_z) zd = CZERO
  npack = n*(n + 1)/2

  ALLOCATE(ap_local(npack), bp_local(npack))
  DO i = 1, npack
    ap_local(i) = ap(i)
    bp_local(i) = bp(i)
  END DO

  ALLOCATE(B_orig(n, n))
  kk = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, n
      DO irow = 1, j
        B_orig(irow, j) = bp_local(kk)
        B_orig(j, irow) = CONJG(B_orig(irow, j))
        kk = kk + 1
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO irow = j, n
        B_orig(irow, j) = bp_local(kk)
        B_orig(j, irow) = CONJG(B_orig(irow, j))
        kk = kk + 1
      END DO
    END DO
  END IF

  CALL CHPGVX(itype, jobz, range, uplo, n, ap_local, bp_local, vl, vu, il, iu, abstol, m, w, z, ldz, &
      work, rwork, iwork, ifail, info)

  DO i = 1, npack
    ap(i) = ap_local(i)
    bp(i) = bp_local(i)
  END DO
  DEALLOCATE(ap_local, bp_local)

  IF (info /= 0 .OR. m <= 0) THEN
    DEALLOCATE(B_orig)
    RETURN
  END IF

  IF (.NOT. compute_z) THEN
    DEALLOCATE(B_orig)
    RETURN
  END IF

  DO i = 1, m
    DO j = i + 1, m
      IF (ABS(w(i) - w(j)) < EIG_TOL) THEN
        info = -301
        DEALLOCATE(B_orig)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(ad_full(n, n), bd_full(n, n), dA_v(n, m), dB_v(n, m), B_v(n, m), vBv_vec(m), Fmat(m, m))
  CALL CGEMM('N', 'N', n, m, n, CONE, B_orig, n, z, ldz, CZERO, B_v, n)

  DO i = 1, m
    vBv_vec(i) = DZERO
    DO k = 1, n
      vBv_vec(i) = vBv_vec(i) + REAL(CONJG(z(k, i))*B_v(k, i))
    END DO
    IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
      info = -300
      DEALLOCATE(B_orig, ad_full, bd_full, dA_v, dB_v, B_v, vBv_vec, Fmat)
      RETURN
    END IF
  END DO

  Fmat = CZERO
  DO i = 1, m
    DO j = 1, m
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0e0*EPSILON(1.0e0)*MAX(ABS(w(i)), ABS(w(j)), 1.0e0)) THEN
          Fmat(i, j) = CONE/DCMPLX(w(j) - w(i), 0.0e0)
        END IF
      END IF
    END DO
  END DO

  DO idir = 1, ndir
    kk = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO irow = 1, j
          ad_full(irow, j) = apd(idir, kk)
          ad_full(j, irow) = CONJG(ad_full(irow, j))
          bd_full(irow, j) = bpd(idir, kk)
          bd_full(j, irow) = CONJG(bd_full(irow, j))
          kk = kk + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO irow = j, n
          ad_full(irow, j) = apd(idir, kk)
          ad_full(j, irow) = CONJG(ad_full(irow, j))
          bd_full(irow, j) = bpd(idir, kk)
          bd_full(j, irow) = CONJG(bd_full(irow, j))
          kk = kk + 1
        END DO
      END DO
    END IF

    CALL CGEMM('N', 'N', n, m, n, CONE, ad_full, n, z, ldz, CZERO, dA_v, n)
    CALL CGEMM('N', 'N', n, m, n, CONE, bd_full, n, z, ldz, CZERO, dB_v, n)

    DO i = 1, m
      v_dA_v = CZERO
      v_dB_v = CZERO
      DO k = 1, n
        v_dA_v = v_dA_v + CONJG(z(k, i))*dA_v(k, i)
        v_dB_v = v_dB_v + CONJG(z(k, i))*dB_v(k, i)
      END DO
      lambda_i = w(i)
      numer = v_dA_v - DCMPLX(lambda_i, 0.0e0)*v_dB_v
      wd(idir, i) = REAL(numer)/vBv_vec(i)
    END DO

    zd(idir, 1:n, 1:m) = CZERO
    DO i = 1, m
      lambda_i = w(i)
      DO j = 1, m
        IF (i /= j) THEN
          numer = CZERO
          DO k = 1, n
            numer = numer + CONJG(z(k, j))*(dA_v(k, i) - DCMPLX(lambda_i, 0.0e0)*dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer/denom
            DO k = 1, n
              zd(idir, k, i) = zd(idir, k, i) + Fmat(i, j)*numer*z(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO
  END DO

  DEALLOCATE(B_orig, ad_full, bd_full, dA_v, dB_v, B_v, vBv_vec, Fmat)

END SUBROUTINE CHPGVX_DV
