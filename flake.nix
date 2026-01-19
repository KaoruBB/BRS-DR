{
  description = "BRS-DR: Bayesian Regression Synthesis for Doubly Robust Estimation - Demo Environment";

  inputs = {
    nixpkgs.url = "github:nixos/nixpkgs/nixos-24.11";
    flake-utils.url = "github:numtide/flake-utils";
  };

  outputs =
    {
      self,
      nixpkgs,
      flake-utils,
      ...
    }@inputs:
    flake-utils.lib.eachDefaultSystem (
      system:
      let
        pkgs = import nixpkgs {
          inherit system;
          config.allowUnfree = true;
        };

        # Custom build for sparseGAM (archived CRAN package)
        sparseGAM = pkgs.rPackages.buildRPackage {
          name = "sparseGAM-1.0";
          src = pkgs.fetchurl {
            url = "https://cran.r-project.org/src/contrib/Archive/sparseGAM/sparseGAM_1.0.tar.gz";
            sha256 = "0qqfsgrp0ll11mws0s54g5nsqxwn2j5kbs60q2zrviv6n8bs8xf0";
          };
          propagatedBuildInputs = with pkgs.rPackages; [
            glmnet
            gam
            Matrix
            MASS
            pracma
            grpreg
          ];
        };

        # Custom build for dbarts (Apple Silicon compatibility)
        dbarts_src = pkgs.rPackages.buildRPackage {
          name = "dbarts-0.9-32";
          src = pkgs.fetchurl {
            url = "https://cran.r-project.org/src/contrib/dbarts_0.9-32.tar.gz";
            sha256 = "1yd2ykcj7kwa4xywdg646cmy637fxk222qlfw142b9zzqwkyv3nf";
          };
        };

        # R packages required for demo.R and base-models.R
        demoDependencies =
          ps:
          let
            # Use custom dbarts on Apple Silicon, standard otherwise
            dbarts_pkg = if system == "aarch64-darwin" then dbarts_src else ps.dbarts;
          in
          (with ps; [
            # Core dependencies for demo.R
            pgdraw
            dplyr
            purrr
            gam
            MCMCpack
            simpleboot
            boot
            MASS

            # Additional dependencies for base-models.R
            glmnet
            sparseGAM
            lgr

            # Optional: included for completeness
            # (not used in current demo.R but available in base-models.R)
            BART
            bcf
            grf
            tmle
            SuperLearner
            randomForest
            ranger
            dbarts_pkg
          ]);

        # R environment with all dependencies
        R_env = pkgs.rWrapper.override {
          packages = demoDependencies pkgs.rPackages;
        };
      in
      {
        devShells.default = pkgs.mkShell {
          name = "brs-dr-demo-env";
          buildInputs = [ R_env ];
          shellHook = ''
            echo "BRS-DR Demo Environment"
            echo "Run: Rscript demo.R"
            echo ""
            echo "Available R packages:"
            echo "  - Core: pgdraw, dplyr, purrr, gam, MCMCpack, simpleboot, boot, MASS"
            echo "  - Extended: glmnet, sparseGAM, BART, bcf, grf, tmle, SuperLearner, etc."
          '';
        };
      }
    );
}
