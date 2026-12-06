!  DGEES_D: Forward-mode differentiated DGEES (Real Schur decomposition)
!
!  Uses eigenvectors of the Schur form T for correct eigenvalue derivatives:
!    dλ_i = l_i^T * dT * r_i / (l_i^T * r_i)
!  where l_i, r_i are left/right eigenvectors of T, and dT = VS^T * dA * VS
!
!  =====================================================================
SUBROUTINE DGEES_D(jobvs, sort, select, n, a, ad, lda, sdim, wr, wrd, &
                   wi, wid, vs, vsd, ldvs, work, workd, lwork, bwork, info)
  IMPLICIT NONE
  ! Schur vector derivatives via Sylvester equation T*P - P*T = G_lower.

  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n
  INTEGER, INTENT(OUT) :: sdim, info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: wr(*), wrd(*), wi(*), wid(*)
  DOUBLE PRECISION, INTENT(OUT) :: vs(ldvs, *), vsd(ldvs, *)
  DOUBLE PRECISION :: work(*), workd(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8

  INTEGER :: i, j, k, lwmin, m_eig, eig_info
  DOUBLE PRECISION :: diff_mag, num_val, den_val, trsyl_scale
  DOUBLE PRECISION :: num_rr, num_ii, num_ri, num_ir
  DOUBLE PRECISION :: den_rr, den_ii, den_ri, den_ir
  DOUBLE PRECISION :: num_re, num_im, den_re, den_im, denom
  DOUBLE PRECISION, ALLOCATABLE :: dT(:,:), temp(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: VL(:,:), VR(:,:), eig_work(:)

  LOGICAL :: LSAME
  EXTERNAL :: DGEES, LSAME, DGEMM, DTREVC, DTRSYL

  IF (N <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 3 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < lwmin) THEN
    INFO = -18
    RETURN
  END IF

  CALL DGEES(jobvs, sort, select, N, A, LDA, SDIM, WR, WI, VS, LDVS, &
             WORK, LWORK, BWORK, INFO)

  IF (INFO /= 0) RETURN

  ALLOCATE(dT(N, N), temp(N, N), VL(N, N), VR(N, N), eig_work(3*N))

  DO i = 1, N
    wrd(i) = DZERO
    wid(i) = DZERO
    DO j = 1, N
      vsd(j, i) = DZERO
    END DO
  END DO

  ! Check for repeated eigenvalues (excluding conjugate pairs)
  i = 1
  DO WHILE (i <= N)
    IF (i < N .AND. ABS(WI(i)) > EIG_TOL) THEN
      j = i + 2
    ELSE
      j = i + 1
    END IF
    DO WHILE (j <= N)
      diff_mag = SQRT((WR(i) - WR(j))**2 + (WI(i) - WI(j))**2)
      IF (diff_mag < EIG_TOL) THEN
        INFO = -200
        DEALLOCATE(dT, temp, VL, VR, eig_work)
        RETURN
      END IF
      IF (j < N .AND. ABS(WI(j)) > EIG_TOL) THEN
        j = j + 2
      ELSE
        j = j + 1
      END IF
    END DO
    IF (i < N .AND. ABS(WI(i)) > EIG_TOL) THEN
      i = i + 2
    ELSE
      i = i + 1
    END IF
  END DO

  ! Compute eigenvectors of the Schur form T (stored in A after DGEES)
  CALL DTREVC('B', 'A', BWORK, N, A, LDA, VL, N, VR, N, N, m_eig, &
              eig_work, eig_info)

  ! Compute dT = VS^T * dA * VS
  CALL DGEMM('N', 'N', N, N, N, DONE, AD, LDA, VS, LDVS, DZERO, temp, N)
  CALL DGEMM('T', 'N', N, N, N, DONE, VS, LDVS, temp, N, DZERO, dT, N)

  ! Compute temp = dT * VR for efficient dot products
  CALL DGEMM('N', 'N', N, N, N, DONE, dT, N, VR, N, DZERO, temp, N)

  ! Extract eigenvalue derivatives using eigenvectors of T
  ! dλ_i = l_i^T * dT * r_i / (l_i^T * r_i)
  i = 1
  DO WHILE (i <= N)
    IF (i < N .AND. ABS(WI(i)) > EIG_TOL) THEN
      ! Complex conjugate pair at positions i, i+1
      ! Right eigenvector: VR(:,i) + i*VR(:,i+1)
      ! Left eigenvector:  VL(:,i) + i*VL(:,i+1)
      ! y^H = VL(:,i)^T - i*VL(:,i+1)^T
      ! y^H * dT * x = (re + i*im) where:
      !   re = VL_i^T*(dT*VR_i) + VL_{i+1}^T*(dT*VR_{i+1})
      !   im = VL_i^T*(dT*VR_{i+1}) - VL_{i+1}^T*(dT*VR_i)
      num_rr = DZERO
      num_ii = DZERO
      num_ri = DZERO
      num_ir = DZERO
      den_rr = DZERO
      den_ii = DZERO
      den_ri = DZERO
      den_ir = DZERO
      DO k = 1, N
        num_rr = num_rr + VL(k, i) * temp(k, i)
        num_ii = num_ii + VL(k, i+1) * temp(k, i+1)
        num_ri = num_ri + VL(k, i) * temp(k, i+1)
        num_ir = num_ir + VL(k, i+1) * temp(k, i)
        den_rr = den_rr + VL(k, i) * VR(k, i)
        den_ii = den_ii + VL(k, i+1) * VR(k, i+1)
        den_ri = den_ri + VL(k, i) * VR(k, i+1)
        den_ir = den_ir + VL(k, i+1) * VR(k, i)
      END DO
      num_re = num_rr + num_ii
      num_im = num_ri - num_ir
      den_re = den_rr + den_ii
      den_im = den_ri - den_ir
      denom = den_re**2 + den_im**2
      wrd(i) = (num_re * den_re + num_im * den_im) / denom
      wid(i) = (num_im * den_re - num_re * den_im) / denom
      wrd(i+1) = wrd(i)
      wid(i+1) = -wid(i)
      i = i + 2
    ELSE
      ! Real eigenvalue: dλ_i = VL(:,i)^T * dT * VR(:,i) / (VL(:,i)^T * VR(:,i))
      num_val = DZERO
      den_val = DZERO
      DO k = 1, N
        num_val = num_val + VL(k, i) * temp(k, i)
        den_val = den_val + VL(k, i) * VR(k, i)
      END DO
      wrd(i) = num_val / den_val
      wid(i) = DZERO
      i = i + 1
    END IF
  END DO

  ! Schur vector derivatives: solve T*P - P*T = -G_lower, then dVS = VS*P
  ! dT still holds G = VS^T * dA * VS; negate lower, zero upper for RHS
  DO j = 1, N
    DO i = 1, j
      dT(i, j) = DZERO
    END DO
    DO i = j+1, N
      dT(i, j) = -dT(i, j)
    END DO
  END DO

  CALL DTRSYL('N', 'N', -1, N, N, A, LDA, A, LDA, dT, N, trsyl_scale, eig_info)

  DO j = 1, N
    dT(j, j) = DZERO
    DO i = j+1, N
      dT(i, j) = dT(i, j) / trsyl_scale
      dT(j, i) = -dT(i, j)
    END DO
  END DO

  CALL DGEMM('N', 'N', N, N, N, DONE, VS, LDVS, dT, N, DZERO, VSD, LDVS)

  DEALLOCATE(dT, temp, VL, VR, eig_work)

END SUBROUTINE DGEES_D
