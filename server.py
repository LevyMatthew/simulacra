#!/usr/bin/env python3
"""
Simple HTTP Server for Phase Field Simulation
Serves the web-based simulation interface
"""

import http.server
import socketserver
import os
import sys
import webbrowser
from pathlib import Path

PORT = 3000  # Changed from 8000
DIRECTORY = os.path.dirname(os.path.abspath(__file__))

class MyHTTPRequestHandler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=DIRECTORY, **kwargs)

    def log_message(self, format, *args):
        """Override to customize logging"""
        print(f"[{self.log_date_time_string()}] {format % args}")

def run_server():
    os.chdir(DIRECTORY)
    
    with socketserver.TCPServer(("", PORT), MyHTTPRequestHandler) as httpd:
        url = f"http://localhost:{PORT}"
        print("=" * 60)
        print("Phase Field PDE Simulation Server")
        print("=" * 60)
        print(f"Server running at: {url}")
        print(f"Serving files from: {DIRECTORY}")
        print("\nPress Ctrl+C to stop the server")
        print("=" * 60)
        
        try:
            # Try to open browser
            try:
                webbrowser.open(url)
                print(f"Opening browser at {url}...")
            except Exception as e:
                print(f"Could not open browser automatically: {e}")
                print(f"Please manually navigate to {url}")
            
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\n\nShutting down server...")
            httpd.server_close()
            print("Server stopped.")

if __name__ == "__main__":
    run_server()
