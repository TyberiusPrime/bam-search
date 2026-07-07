{
  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/release-26.05";
    utils.url = "github:numtide/flake-utils";
    naersk.url = "github:nmattia/naersk";
    naersk.inputs.nixpkgs.follows = "nixpkgs";
    rust-overlay.url = "github:oxalica/rust-overlay";
    rust-overlay.inputs.nixpkgs.follows = "nixpkgs";
  };

  outputs =
    {
      self,
      nixpkgs,
      utils,
      naersk,
      rust-overlay,
    }:
    utils.lib.eachDefaultSystem (
      system:
      let
        overlays = [ (import rust-overlay) ];
        pkgs = import nixpkgs { inherit system overlays; };
        rust = pkgs.rust-bin.stable."1.93.1".default.override {
          targets = [ "x86_64-unknown-linux-musl" ];
          extensions = [
            "llvm-tools-preview"
            "rust-analyzer"
          ];
        };

        naersk-lib = naersk.lib."${system}".override {
          cargo = rust;
          rustc = rust;
        };

        mypython = pkgs.python3.withPackages (
          ps: with ps; [
            h5py
            anndata
            pytest
          ]
        );
      in
      rec {
        packages.bam-search =
          (naersk-lib.buildPackage {
            pname = "bam-search";
            root = ./bam_search;
            nativeBuildInputs = with pkgs; [ pkg-config ];
            buildInputs = with pkgs; [ hdf5 ];
            release = true;
            CARGO_PROFILE_RELEASE_debug = "0";
          }).overrideAttrs
            {
              postInstall = ''
                install -Dm644 ${./bam_search/completions/bam-search.fish} \
                  $out/share/fish/vendor_completions.d/bam-search.fish
              '';
            };

        packages.bam-search_other_linux =
          (naersk-lib.buildPackage {
            pname = "bam-search";
            root = ./bam_search;
            nativeBuildInputs = with pkgs; [
              pkg-config
              patchelf
            ];
            buildInputs = with pkgs; [ hdf5 ];
            release = true;
            CARGO_PROFILE_RELEASE_debug = "0";
          }).overrideAttrs
            {
              postInstall = ''
                patchelf $out/bin/bam-search --set-interpreter "/lib64/ld-linux-x86-64.so.2"
              '';
            };

        packages.bam-search-docker =
          let
            binary = packages.bam-search_other_linux;
          in
          pkgs.dockerTools.buildLayeredImage {
            name = "bam-search";
            tag = "latest";
            contents = [
              pkgs.busybox
              pkgs.glibc
              pkgs.hdf5
              binary
            ];
            config = {
              Env = [ "PATH=/usr/local/bin:/bin" ];
              Entrypoint = [ "/bin/bam-search" ];
              WorkingDir = "/work";
            };
          };

        packages.check = naersk-lib.buildPackage {
          src = ./bam_search;
          mode = "check";
          name = "bam-search";
          nativeBuildInputs = with pkgs; [ pkg-config ];
          buildInputs = with pkgs; [ hdf5 ];
        };

        packages.test = naersk-lib.buildPackage {
          pname = "bam-search";
          root = ./bam_search;
          mode = "test";
          nativeBuildInputs = with pkgs; [ pkg-config ];
          buildInputs = with pkgs; [ hdf5 ];
        };

        # Cross-check every bam-search export against anndata itself.
        # Runs via `nix flake check`.
        checks.pytest = pkgs.runCommand "bam-search-pytest" {
          buildInputs = [
            mypython
            packages.bam-search
          ];
          bam_search_BIN = "${packages.bam-search}/bin/bam-search";
        } ''
          export HOME="$TMPDIR"
          ${mypython}/bin/python -m pytest ${./tests} -q -p no:cacheprovider --tb=short
          touch "$out"
        '';

        defaultPackage = packages.bam-search;

        apps.bam-search = utils.lib.mkApp { drv = packages.bam-search; };
        defaultApp = apps.bam-search;

        devShell = pkgs.mkShell {
          shellHook = ''
            #export RUSTFLAGS="-C link-arg=-fuse-ld=mold"
          '';
          nativeBuildInputs = [
            pkgs.bacon
            pkgs.cargo-nextest
            pkgs.hdf5
            pkgs.mold
            pkgs.pkg-config
            pkgs.ripgrep
            mypython
            rust
          ];
        };
      }
    );
}
