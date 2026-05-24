mpiexec --mca btl_vader_single_copy_mechanism none -n 4 ./svd     -file /scratch/Seminario_ACCI/A64_30.petsc \
                        -fileb /scratch/Seminario_ACCI/b64_30_forbild.petsc \
                        -filex x_svd_64.m \
                        -svd_nsv 200 \
                        -svd_max_it 1000 \
                        -svd_tol 1e-8 \
                        -svd_monitor \
                        -svd_view \
                        -svd_converged_reason

