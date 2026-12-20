
################################################################################
##                                                                            ##
##  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   ##
##                                                                            ##
##  Copyright 2015-2026 NCrystal developers                                   ##
##                                                                            ##
##  Licensed under the Apache License, Version 2.0 (the "License");           ##
##  you may not use this file except in compliance with the License.          ##
##  You may obtain a copy of the License at                                   ##
##                                                                            ##
##      http://www.apache.org/licenses/LICENSE-2.0                            ##
##                                                                            ##
##  Unless required by applicable law or agreed to in writing, software       ##
##  distributed under the License is distributed on an "AS IS" BASIS,         ##
##  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  ##
##  See the License for the specific language governing permissions and       ##
##  limitations under the License.                                            ##
##                                                                            ##
################################################################################

def short_description():
    return 'Serve a zipped website build of ncrystal-datalib locally'

def main( parser ):
    parser.init( short_description() + """. The zip is unpacked in a
    temporary directory, which is removed again when the server is stopped
    (Ctrl-C).""" )
    parser.add_argument( 'zipfile', help='Zip file with the website build' )
    parser.add_argument( '--port', type=int, default=0,
                         help='Port (default: any free port)' )
    args = parser.parse_args()

    import pathlib
    import tempfile
    import zipfile
    zf = pathlib.Path( args.zipfile ).expanduser()
    if not zf.is_file():
        parser.error(f'File not found: {zf}')
    if not zipfile.is_zipfile( zf ):
        parser.error(f'Not a zip file: {zf}')

    #Clean up also when stopped by SIGTERM or a closed terminal:
    import signal
    def _stop( *a ):
        raise KeyboardInterrupt
    for s in ( 'SIGINT', 'SIGTERM', 'SIGHUP' ):
        if hasattr( signal, s ):
            signal.signal( getattr( signal, s ), _stop )

    with tempfile.TemporaryDirectory( prefix='ncpreviewsite_' ) as tmpdir:
        with zipfile.ZipFile( zf ) as z:
            z.extractall( tmpdir )#(extract sanitises member names)
        roots = sorted( p.parent for p in
                        pathlib.Path( tmpdir ).rglob( 'index.html' ) )
        if not roots:
            parser.error(f'No index.html in {zf}')
        _serve( roots[0], args.port )

def _serve( root, port ):
    import functools
    import http.server
    import json

    #Open directly on the validation plots if the build has only one material:
    url_hash = ''
    vi = root / 'validation' / 'index.json'
    if vi.is_file():
        mats = json.loads( vi.read_text() ).get( 'materials' ) or []
        if len( mats ) == 1:
            url_hash = f'#cfg=stdlib::{mats[0]}&view=validation'

    #Types which browsers need, but which older Pythons do not know:
    base = http.server.SimpleHTTPRequestHandler
    types = dict( base.extensions_map )
    types.update( { '.wasm' : 'application/wasm',
                    '.mjs' : 'text/javascript' } )

    class Handler( base ):
        extensions_map = types
        def log_message( self, *a ):
            pass

    handler = functools.partial( Handler, directory = str(root) )
    with http.server.ThreadingHTTPServer( ( '127.0.0.1', port ),
                                          handler ) as srv:
        port = srv.server_address[1]
        print(f'Serving {root.name}. Open this address in a browser:')
        print()
        print(f'  http://localhost:{port}/{url_hash}')
        print()
        print('Stop with Ctrl-C (the unpacked files are then removed).')
        try:
            srv.serve_forever()
        except KeyboardInterrupt:
            print()
